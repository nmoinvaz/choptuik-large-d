//! Numbers printed and read as C's printf, atof and atoi do them.

fn odd(x: f64) -> Option<String> {
    let sign = if x.is_sign_negative() { "-" } else { "" };
    if x.is_nan() {
        Some(format!("{sign}nan"))
    } else if x.is_infinite() {
        Some(format!("{sign}inf"))
    } else {
        None
    }
}

/// %.*e
pub fn e(x: f64, p: usize) -> String {
    odd(x).unwrap_or_else(|| {
        let s = format!("{x:.p$e}");
        let (m, exp) = s.split_once('e').expect("an exponent");
        let exp: i32 = exp.parse().expect("an integer");
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{m}e{sign}{:02}", exp.abs())
    })
}

/// %.*f
pub fn f(x: f64, p: usize) -> String {
    odd(x).unwrap_or_else(|| format!("{x:.p$}"))
}

/// %.17g
pub fn g17(x: f64) -> String {
    let bare = |s: &str| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if x == 0.0 || !x.is_finite() {
        return odd(x).unwrap_or_else(|| format!("{x}"));
    }
    let s = e(x, 16);
    let (m, exp) = s.split_once('e').expect("an exponent");
    let exp10: i32 = exp.parse().expect("an integer");
    if (-4..17).contains(&exp10) {
        bare(&f(x, (16 - exp10) as usize))
    } else {
        format!("{}e{exp}", bare(m))
    }
}

/// the number at the start of s, zero when there is none
pub fn atof(s: &str) -> f64 {
    let s = s.trim_start();
    (1..=s.len())
        .rev()
        .filter_map(|n| s.get(..n))
        .find_map(|s| s.parse().ok())
        .unwrap_or(0.0)
}

pub fn atoi(s: &str) -> i64 {
    let s = s.trim_start();
    (1..=s.len())
        .rev()
        .filter_map(|n| s.get(..n))
        .find_map(|s| s.parse().ok())
        .unwrap_or(0)
}

/// drand48 from its default seed
pub struct Drand48(u64);

impl Drand48 {
    pub fn new() -> Self {
        Drand48(0x1234_ABCD_330E)
    }
    pub fn draw(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(0x5_DEEC_E66D).wrapping_add(0xB)) & ((1 << 48) - 1);
        self.0 as f64 / (1u64 << 48) as f64
    }
}

impl Default for Drand48 {
    fn default() -> Self {
        Self::new()
    }
}
