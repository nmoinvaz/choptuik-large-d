//! A fork-join team for the horizon series' short phases (#1124): helper threads that spin for a bounded time after a job
//! and then park, so that a phase of a few hundred microseconds is not paid for in thread wakeups (rayon's park and
//! wake cost about 130 us of wall and 300 us of system time per fork-join on dh370). Each `run` is a barrier: the
//! caller runs jobs beside the helpers and returns when every job is done. It computes nothing itself, so a job's
//! result does not depend on the thread that ran it.
use std::cell::UnsafeCell;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering::*};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

/// bits of the job count and of the taken count in `Shared::state`; the generation sits above them
const NB: u32 = 20;

/// how long an idle helper spins before it parks, microseconds (the environment's HP_TEAM_SPIN_US replaces it)
const SPIN_US: u64 = 300;

type Job = *const (dyn Fn(usize) + Sync);

struct Shared {
    /// generation << 2 NB | jobs << NB | jobs taken
    state: AtomicU64,
    done: AtomicUsize,
    job: UnsafeCell<Option<Job>>,
    stop: AtomicBool,
    panicked: AtomicBool,
    parked: AtomicUsize,
    lock: Mutex<()>,
    cv: Condvar,
    spin: Duration,
}

// `job` is written only by `Team::run` before it publishes `state`, and read after a job is taken from that state
unsafe impl Sync for Shared {}
unsafe impl Send for Shared {}

/// a horizon evaluation's team, when `HP_TEAM=1` makes one (`horizon_team`); None runs each phase as before
pub type TeamRef<'a> = Option<&'a std::cell::RefCell<Team>>;

pub struct Team {
    sh: Arc<Shared>,
    gen: u64,
    handles: Vec<std::thread::JoinHandle<()>>,
}

fn take(sh: &Shared) -> Option<usize> {
    let mut v = sh.state.load(Acquire);
    loop {
        let (n, t) = ((v >> NB) & ((1 << NB) - 1), v & ((1 << NB) - 1));
        if t >= n {
            return None;
        }
        match sh.state.compare_exchange_weak(v, v + 1, AcqRel, Acquire) {
            Ok(_) => return Some(t as usize),
            Err(x) => v = x,
        }
    }
}

fn has_work(sh: &Shared) -> bool {
    let v = sh.state.load(SeqCst);
    ((v >> NB) & ((1 << NB) - 1)) > (v & ((1 << NB) - 1))
}

fn run_one(sh: &Shared, i: usize) {
    // SAFETY: `run` keeps the closure alive until `done` reaches the job count, and `i` was taken from this generation
    let f = unsafe { (*sh.job.get()).expect("team job") };
    if catch_unwind(AssertUnwindSafe(|| unsafe { (*f)(i) })).is_err() {
        sh.panicked.store(true, Relaxed);
    }
    sh.done.fetch_add(1, Release);
}

fn worker(sh: Arc<Shared>) {
    let mut idle = Instant::now();
    let mut spins = 0u32;
    loop {
        if sh.stop.load(Relaxed) {
            return;
        }
        if let Some(i) = take(&sh) {
            run_one(&sh, i);
            idle = Instant::now();
            spins = 0;
            continue;
        }
        std::hint::spin_loop();
        spins += 1;
        if spins % 64 == 0 && idle.elapsed() > sh.spin {
            let mut g = sh.lock.lock().unwrap();
            sh.parked.fetch_add(1, SeqCst);
            while !has_work(&sh) && !sh.stop.load(SeqCst) {
                g = sh.cv.wait(g).unwrap();
            }
            sh.parked.fetch_sub(1, SeqCst);
            drop(g);
            idle = Instant::now();
            spins = 0;
        }
    }
}

impl Team {
    /// a team of `helpers` threads beside the caller
    pub fn new(helpers: usize) -> Team {
        let us = std::env::var("HP_TEAM_SPIN_US").ok().and_then(|v| v.parse().ok()).unwrap_or(SPIN_US);
        let sh = Arc::new(Shared {
            state: AtomicU64::new(0),
            done: AtomicUsize::new(0),
            job: UnsafeCell::new(None),
            stop: AtomicBool::new(false),
            panicked: AtomicBool::new(false),
            parked: AtomicUsize::new(0),
            lock: Mutex::new(()),
            cv: Condvar::new(),
            spin: Duration::from_micros(us),
        });
        let handles = (0..helpers)
            .map(|i| {
                let s = sh.clone();
                std::thread::Builder::new()
                    .name(format!("hp-team-{i}"))
                    .stack_size(64 << 20)
                    .spawn(move || worker(s))
                    .expect("team thread")
            })
            .collect();
        Team { sh, gen: 0, handles }
    }

    /// the threads that run jobs, the caller included
    pub fn threads(&self) -> usize {
        self.handles.len() + 1
    }

    /// f(0), ..., f(n - 1) on the team's threads and the caller's, returning when all are done
    pub fn run(&mut self, n: usize, f: &(dyn Fn(usize) + Sync)) {
        assert!(n < (1 << NB), "team: too many jobs");
        if n == 0 {
            return;
        }
        let sh = &*self.sh;
        sh.done.store(0, Relaxed);
        // SAFETY: the closure outlives this call, which waits for every job before it returns
        unsafe { *sh.job.get() = Some(std::mem::transmute::<&(dyn Fn(usize) + Sync), Job>(f)) };
        self.gen += 1;
        sh.state.store((self.gen << (2 * NB)) | ((n as u64) << NB), SeqCst);
        if sh.parked.load(SeqCst) > 0 {
            let _g = sh.lock.lock().unwrap();
            sh.cv.notify_all();
        }
        while let Some(i) = take(sh) {
            run_one(sh, i);
        }
        let mut spins = 0u32;
        while sh.done.load(Acquire) < n {
            std::hint::spin_loop();
            spins += 1;
            if spins % 4096 == 0 {
                std::thread::yield_now();
            }
        }
        if sh.panicked.swap(false, Relaxed) {
            panic!("a team job panicked");
        }
    }
}

impl Drop for Team {
    fn drop(&mut self) {
        self.sh.stop.store(true, SeqCst);
        {
            let _g = self.sh.lock.lock().unwrap();
            self.sh.cv.notify_all();
        }
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

/// The results of a team's jobs: slot i is written by job i alone
pub struct Slots<T>(Vec<UnsafeCell<T>>);

// each slot is written by one job and read after the `run` that wrote it returns
unsafe impl<T: Send> Sync for Slots<T> {}

impl<T: Copy> Slots<T> {
    pub fn new(n: usize, fill: T) -> Self {
        Slots((0..n).map(|_| UnsafeCell::new(fill)).collect())
    }
    /// SAFETY: no other job writes or reads slot i during the run
    pub fn set(&self, i: usize, v: T) {
        unsafe { *self.0[i].get() = v };
    }
    pub fn get(&self, i: usize) -> T {
        unsafe { *self.0[i].get() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// every job of many runs of varying length runs once, on a team that parks between runs
    #[test]
    fn jobs_run_once() {
        let mut t = Team::new(3);
        let hits = Slots::new(64, 0u32);
        for round in 0..400usize {
            let n = 1 + round % 37;
            for i in 0..n {
                hits.set(i, 0);
            }
            t.run(n, &|i| hits.set(i, hits.get(i) + 1));
            assert!((0..n).all(|i| hits.get(i) == 1), "round {round}");
            if round % 50 == 0 {
                std::thread::sleep(Duration::from_millis(2));
            }
        }
    }

    /// the control: a run that skips a job is seen by the check
    #[test]
    fn skipped_job_is_seen() {
        let mut t = Team::new(2);
        let hits = Slots::new(8, 0u32);
        t.run(8, &|i| {
            if i != 5 {
                hits.set(i, 1)
            }
        });
        assert!((0..8).any(|i| hits.get(i) != 1));
    }
}
