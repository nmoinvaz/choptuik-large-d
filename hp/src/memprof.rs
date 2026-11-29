//! Allocation profile (feature `memprof`, #1119 step 3): a global allocator that counts the live bytes and their peak
//! and keeps a table of the live allocations of at least `BIG` bytes with the thread that made each. A snapshot of that
//! table is taken whenever the live total passes the last snapshot's by 2%, so the last one lies within 2% of the peak.
//! The allocator itself never allocates: its tables are statics and the thread id is a const thread-local.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicUsize, Ordering::*};

/// the smallest allocation the table lists
pub const BIG: usize = 1 << 20;
const BITS: u32 = 18;
const SLOTS: usize = 1 << BITS;
const SNAP_MAX: usize = 1 << 16;
const EMPTY: usize = 0;
const TOMB: usize = 1;
const BUSY: usize = 2;

struct Slot {
    ptr: AtomicUsize,
    size: AtomicUsize,
    tid: AtomicU32,
}

#[allow(clippy::declare_interior_mutable_const)]
const SLOT: Slot = Slot { ptr: AtomicUsize::new(EMPTY), size: AtomicUsize::new(0), tid: AtomicU32::new(0) };
static TABLE: [Slot; SLOTS] = [SLOT; SLOTS];

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static DROPPED: AtomicUsize = AtomicUsize::new(0);
static NEXT_TID: AtomicU32 = AtomicU32::new(1);

#[allow(clippy::declare_interior_mutable_const)]
const Z: AtomicUsize = AtomicUsize::new(0);
static SNAP_SIZE: [AtomicUsize; SNAP_MAX] = [Z; SNAP_MAX];
static SNAP_TID: [AtomicUsize; SNAP_MAX] = [Z; SNAP_MAX];
static SNAP_N: AtomicUsize = AtomicUsize::new(0);
static SNAP_TOTAL: AtomicUsize = AtomicUsize::new(0);
static SNAP_BUSY: AtomicBool = AtomicBool::new(false);

thread_local! {
    static TID: Cell<u32> = const { Cell::new(0) };
}

fn tid() -> u32 {
    TID.with(|t| {
        if t.get() == 0 {
            t.set(NEXT_TID.fetch_add(1, Relaxed));
        }
        t.get()
    })
}

fn home(p: usize) -> usize {
    (((p as u64) >> 4).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - BITS)) as usize
}

fn insert(p: usize, size: usize) {
    let mut i = home(p);
    for _ in 0..SLOTS {
        let s = &TABLE[i];
        let cur = s.ptr.load(Acquire);
        if (cur == EMPTY || cur == TOMB) && s.ptr.compare_exchange(cur, BUSY, AcqRel, Relaxed).is_ok() {
            s.size.store(size, Relaxed);
            s.tid.store(tid(), Relaxed);
            s.ptr.store(p, Release);
            return;
        }
        i = (i + 1) & (SLOTS - 1);
    }
    DROPPED.fetch_add(1, Relaxed);
}

fn remove(p: usize) {
    let mut i = home(p);
    for _ in 0..SLOTS {
        let s = &TABLE[i];
        match s.ptr.load(Acquire) {
            EMPTY => return,
            q if q == p => {
                s.ptr.store(TOMB, Release);
                return;
            }
            _ => {}
        }
        i = (i + 1) & (SLOTS - 1);
    }
}

/// false when another thread's snapshot was in progress, which may have started before the caller's change
fn snapshot() -> bool {
    if SNAP_BUSY.swap(true, Acquire) {
        return false;
    }
    SNAP_TOTAL.store(LIVE.load(Relaxed), Relaxed);
    let mut n = 0;
    for s in TABLE.iter() {
        let p = s.ptr.load(Acquire);
        if p > BUSY && n < SNAP_MAX {
            SNAP_SIZE[n].store(s.size.load(Relaxed), Relaxed);
            SNAP_TID[n].store(s.tid.load(Relaxed) as usize, Relaxed);
            n += 1;
        }
    }
    SNAP_N.store(n, Release);
    SNAP_BUSY.store(false, Release);
    true
}

#[inline]
fn add(p: *mut u8, size: usize) {
    if p.is_null() {
        return;
    }
    let live = LIVE.fetch_add(size, Relaxed) + size;
    PEAK.fetch_max(live, Relaxed);
    if size >= BIG {
        insert(p as usize, size);
    }
    let at = SNAP_TOTAL.load(Relaxed);
    if live > at + at / 50 {
        let _ = snapshot();
    }
}

#[inline]
fn sub(p: *mut u8, size: usize) {
    LIVE.fetch_sub(size, Relaxed);
    if size >= BIG {
        remove(p as usize);
    }
}

pub struct Counting;

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = System.alloc(l);
        add(p, l.size());
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = System.alloc_zeroed(l);
        add(p, l.size());
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        sub(p, l.size());
        System.dealloc(p, l);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        let q = System.realloc(p, l, new);
        if !q.is_null() {
            sub(p, l.size());
            add(q, new);
        }
        q
    }
}

#[global_allocator]
static ALLOC: Counting = Counting;

/// the peak so far and the table at the last snapshot
pub struct Report {
    /// peak of the live bytes since `reset`
    pub peak: usize,
    /// live bytes now
    pub live: usize,
    /// live bytes at the snapshot
    pub snap_total: usize,
    /// (size, thread id) of every live allocation of at least `BIG` bytes at the snapshot
    pub big: Vec<(usize, u32)>,
    /// big allocations the table had no room for
    pub dropped: usize,
}

/// start a new peak: the peak and the snapshot restart from the live bytes now
pub fn reset() {
    PEAK.store(LIVE.load(Relaxed), Relaxed);
    SNAP_TOTAL.store(0, Relaxed);
    DROPPED.store(0, Relaxed);
}

pub fn report() -> Report {
    // the state now is the peak's if nothing since passed it
    if LIVE.load(Relaxed) >= SNAP_TOTAL.load(Relaxed) {
        let _ = snapshot();
    }
    while SNAP_BUSY.load(Acquire) {
        std::hint::spin_loop();
    }
    let n = SNAP_N.load(Acquire);
    let big = (0..n).map(|i| (SNAP_SIZE[i].load(Relaxed), SNAP_TID[i].load(Relaxed) as u32)).collect();
    Report {
        peak: PEAK.load(Relaxed),
        live: LIVE.load(Relaxed),
        snap_total: SNAP_TOTAL.load(Relaxed),
        big,
        dropped: DROPPED.load(Relaxed),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::hint::black_box;

    // sizes no other test allocates, so that parallel tests cannot add or hide them
    const A: usize = 5_000_011;
    const B: usize = 3_000_017;
    const SMALL: usize = 600_011;

    // the table as it is now, whatever the parallel tests did to the peak
    fn report_now() -> Report {
        while !snapshot() {}
        report()
    }

    fn has(r: &Report, size: usize) -> usize {
        r.big.iter().filter(|(s, _)| *s == size).count()
    }

    #[test]
    fn lists_big_allocations_of_the_peak() {
        reset();
        let a = black_box(vec![1u8; A]);
        let small = black_box(vec![1u8; SMALL]);
        let r = report_now();
        assert_eq!(has(&r, A), 1);
        // control: the table lists only allocations of at least BIG bytes
        assert_eq!(has(&r, SMALL), 0);
        assert!(r.peak >= A + SMALL);
        drop((a, small));
        // after reset and a drop the table no longer lists A
        reset();
        let b = black_box(vec![1u8; B]);
        let r = report_now();
        assert_eq!(has(&r, A), 0);
        assert_eq!(has(&r, B), 1);
        drop(b);
    }

    #[test]
    fn counts_threads_and_realloc() {
        reset();
        let hold: Vec<_> = (0..3)
            .map(|_| std::thread::spawn(|| black_box(vec![1u8; B + 7])))
            .collect::<Vec<_>>()
            .into_iter()
            .map(|h| h.join().unwrap())
            .collect();
        let mut g = black_box(Vec::<u8>::with_capacity(BIG + 1));
        g.reserve_exact(A + 5);
        let r = report_now();
        assert_eq!(has(&r, B + 7), 3);
        let mut tids: Vec<u32> = r.big.iter().filter(|(s, _)| *s == B + 7).map(|(_, t)| *t).collect();
        tids.sort_unstable();
        tids.dedup();
        assert_eq!(tids.len(), 3, "one thread id per allocating thread");
        // the grown buffer is listed at its new size only
        assert_eq!(has(&r, BIG + 1), 0);
        assert_eq!(has(&r, A + 5), 1);
        assert!(g.capacity() >= A + 5);
        drop((hold, g));
    }
}
