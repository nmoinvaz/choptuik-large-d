use multidouble::big::Big;
use outerfast::{io, lg};
#[test]
fn lg_file() {
    let Ok(p) = std::env::var("LGFILE") else { return };
    let mut bad = 0;
    for l in std::fs::read_to_string(p).unwrap().lines() {
        let (t, h) = l.split_once(' ').unwrap();
        let x: Big<5> = io::parse_big(t).unwrap();
        let want = f64::from_bits(u64::from_str_radix(h, 16).unwrap());
        let got = lg(x);
        if got != want { bad += 1; eprintln!("{t} {got:e} {want:e} {}", (got - want) / want); }
    }
    assert_eq!(bad, 0);
}

#[test]
fn pow10_file() {
    let Ok(p) = std::env::var("PWFILE") else { return };
    let mut bad = 0;
    for l in std::fs::read_to_string(p).unwrap().lines() {
        let (a, b) = l.split_once(' ').unwrap();
        let e = f64::from_bits(u64::from_str_radix(a, 16).unwrap());
        let want = f64::from_bits(u64::from_str_radix(b, 16).unwrap());
        if outerfast::pow10(e) != want { bad += 1; }
    }
    assert_eq!(bad, 0, "mismatches");
}
