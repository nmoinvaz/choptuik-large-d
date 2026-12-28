//! Numbers as `[-]<hex>p<exp>`, the value hex · 2^exp, exact. The input is lines of `key tokens...`.
use crate::Cfg;
use multidouble::big::Big;
use std::collections::HashMap;

pub fn parse_big<const N: usize>(tok: &str) -> Result<Big<N>, String> {
    let (neg, rest) = match tok.strip_prefix('-') {
        Some(r) => (true, r),
        None => (false, tok),
    };
    let (hex, exp) = rest.split_once('p').ok_or_else(|| format!("{tok}: no p"))?;
    let e: i64 = exp.parse().map_err(|_| format!("{tok}: bad exponent"))?;
    let mut limbs = Vec::new();
    let mut end = hex.len();
    while end > 0 {
        let start = end.saturating_sub(16);
        limbs.push(u64::from_str_radix(&hex[start..end], 16).map_err(|_| format!("{tok}: bad hex"))?);
        end = start;
    }
    Ok(Big::from_limbs(neg, &limbs, e))
}

pub fn fmt_big<const N: usize>(x: Big<N>) -> String {
    if x.is_zero() {
        return "0p0".into();
    }
    let mut s = String::new();
    if x.is_negative() {
        s.push('-');
    }
    let l = x.limbs();
    s.push_str(&format!("{:x}", l[N - 1]));
    for w in l[..N - 1].iter().rev() {
        s.push_str(&format!("{w:016x}"));
    }
    s.push_str(&format!("p{}", x.exponent() - 64 * N as i64));
    s
}

pub fn lines(text: &str) -> HashMap<&str, Vec<&str>> {
    text.lines()
        .filter_map(|l| {
            let mut it = l.split_whitespace();
            it.next().map(|k| (k, it.collect()))
        })
        .collect()
}

fn one<'a>(m: &HashMap<&str, Vec<&'a str>>, k: &str) -> Result<&'a str, String> {
    m.get(k).and_then(|v| v.first().copied()).ok_or_else(|| format!("missing {k}"))
}

fn nums<const N: usize>(m: &HashMap<&str, Vec<&str>>, k: &str, len: usize) -> Result<Vec<Big<N>>, String> {
    let v = m.get(k).ok_or_else(|| format!("missing {k}"))?;
    if v.len() != len {
        return Err(format!("{k}: {} numbers, expected {len}", v.len()));
    }
    v.iter().map(|t| parse_big(t)).collect()
}

pub fn parse_cfg<const N: usize>(m: &HashMap<&str, Vec<&str>>) -> Result<Cfg<N>, String> {
    let int = |k| one(m, k)?.parse::<usize>().map_err(|e| format!("{k}: {e}"));
    let flt = |k| one(m, k)?.parse::<f64>().map_err(|e| format!("{k}: {e}"));
    let mm = int("M")?;
    let opt = |k: &str| -> Result<Option<Big<N>>, String> { m.get(k).map(|v| parse_big(v[0])).transpose() };
    Ok(Cfg {
        m: mm,
        j: int("J")?,
        jc: int("Jc")?,
        s0: flt("s0")?,
        send: flt("send")?,
        ltol: flt("ltol")?,
        n: parse_big(one(m, "n")?)?,
        half: parse_big(one(m, "half")?)?,
        psign: opt("psign")?,
        bump: opt("bump")?,
        a: nums(m, "A", mm * mm)?,
        p: nums(m, "P", mm * mm)?,
        b0: nums(m, "b0", mm)?,
        m0: nums(m, "m0", mm)?,
    })
}
