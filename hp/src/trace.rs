//! A timeline of one residual's spans, off unless the environment sets `HP_TRACE=<file>` (#1124). It reads the clock and
//! appends TSV lines to the file; no arithmetic depends on it. `begin` starts the clock, spans are recorded until
//! `end`, which writes them and the accumulators.
//!
//! Columns of a span line: `S`, name, rayon thread index (-1 off the pool), arg, start and end seconds. An accumulator
//! line: `A`, name, calls, seconds.
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

struct Ev {
    name: &'static str,
    th: i64,
    arg: i64,
    a: f64,
    b: f64,
}

struct Log {
    t0: Option<Instant>,
    ev: Vec<Ev>,
}

static LOG: Mutex<Log> = Mutex::new(Log { t0: None, ev: Vec::new() });
static PATH: OnceLock<Option<String>> = OnceLock::new();

/// the accumulators: calls and nanoseconds of each category, summed over threads. hz_sum: one sum (or, with the team, one
/// lane vector of one); hz_phase: the horizon loop's five sum phases as the loop waits for them; hz_apply: the residual
/// closures of the solves (D f and the rest), hz_dtau: the two d/dtau of each order; hz_ssolve, hz_psolve: the solves
/// whole, so the LU part is the solve less its apply; hz_loop and hz_total: the order loop and `horizon_mob`
pub const NAMES: [&str; 12] = [
    "hz_sum", "hz_ssolve", "hz_psolve", "hz_step_scope", "hz_step_serial", "hz_loop", "tc_ssolve", "tc_lu", "hz_phase",
    "hz_total", "hz_apply", "hz_dtau",
];
pub const HZ_SUM: usize = 0;
pub const HZ_SSOLVE: usize = 1;
pub const HZ_PSOLVE: usize = 2;
pub const HZ_STEP_SCOPE: usize = 3;
pub const HZ_STEP_SERIAL: usize = 4;
pub const HZ_LOOP: usize = 5;
pub const TC_SSOLVE: usize = 6;
pub const TC_LU: usize = 7;
pub const HZ_PHASE: usize = 8;
pub const HZ_TOTAL: usize = 9;
pub const HZ_APPLY: usize = 10;
pub const HZ_DTAU: usize = 11;
static CALLS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
static NANOS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];

fn path() -> &'static Option<String> {
    PATH.get_or_init(|| std::env::var("HP_TRACE").ok().filter(|p| !p.is_empty()))
}

/// whether the trace is on
pub fn on() -> bool {
    path().is_some()
}

/// the clock when on, for `acc` and `Span`
#[inline(always)]
pub fn tick() -> Option<Instant> {
    if on() {
        Some(Instant::now())
    } else {
        None
    }
}

/// adds the time since t to category c
#[inline(always)]
pub fn acc(c: usize, t: Option<Instant>) {
    if let Some(t) = t {
        CALLS[c].fetch_add(1, Relaxed);
        NANOS[c].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
    }
}

fn thread() -> i64 {
    rayon::current_thread_index().map_or(-1, |i| i as i64)
}

/// a span of the named work, recorded when dropped
pub struct Span(Option<(&'static str, i64, Instant)>);

pub fn span(name: &'static str, arg: i64) -> Span {
    Span(tick().map(|t| (name, arg, t)))
}

impl Drop for Span {
    fn drop(&mut self) {
        if let Some((name, arg, a)) = self.0.take() {
            let b = Instant::now();
            let mut l = LOG.lock().unwrap();
            if let Some(t0) = l.t0 {
                let (a, b) = (a.saturating_duration_since(t0).as_secs_f64(), b.saturating_duration_since(t0).as_secs_f64());
                l.ev.push(Ev { name, th: thread(), arg, a, b });
            }
        }
    }
}

/// a mark at the present time (a span of no length)
pub fn mark(name: &'static str, arg: i64) {
    drop(span(name, arg));
}

/// starts the clock and clears the log and the accumulators
pub fn begin() {
    if on() {
        let mut l = LOG.lock().unwrap();
        l.t0 = Some(Instant::now());
        l.ev.clear();
        for c in 0..NAMES.len() {
            CALLS[c].store(0, Relaxed);
            NANOS[c].store(0, Relaxed);
        }
    }
}

/// appends the spans and the accumulators to the file and stops recording
pub fn end() {
    let Some(p) = path() else { return };
    use std::io::Write;
    let mut l = LOG.lock().unwrap();
    let Some(t0) = l.t0.take() else { return };
    let mut out = std::io::BufWriter::new(std::fs::OpenOptions::new().create(true).append(true).open(p).expect("HP_TRACE file"));
    let total = t0.elapsed().as_secs_f64();
    writeln!(out, "R\tresidual\t{total:.6}").unwrap();
    l.ev.sort_by(|x, y| x.a.total_cmp(&y.a));
    for e in l.ev.drain(..) {
        writeln!(out, "S\t{}\t{}\t{}\t{:.6}\t{:.6}", e.name, e.th, e.arg, e.a, e.b).unwrap();
    }
    for (c, n) in NAMES.iter().enumerate() {
        writeln!(out, "A\t{n}\t{}\t{:.6}", CALLS[c].load(Relaxed), NANOS[c].load(Relaxed) as f64 * 1e-9).unwrap();
    }
}
