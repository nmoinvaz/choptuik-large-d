//! `rtshoot eqrhs IN`: the right sides of the equations, the first xi-derivatives of the seven fields at one node, in
//! double-double. IN holds the numbers `D|eps hi lo`, `M`, `x`, `mu hi lo` and then, for each field in the order of eqs.rs, its M
//! values as `hi lo`. The line `field j hi lo` of each derivative goes to the output. rt_shoot_rhs_check.py compares them with the
//! derivatives of Omega_i.
use super::*;
use multishoot::{Equations, Work};

pub fn rhs<const B: usize>(text: &str) -> Result<(), String> {
    let mut it = text.split_whitespace();
    let w = it.next() == Some("eps");
    let mut v = it.map(|s| s.parse::<f64>().map_err(|e| format!("eqrhs: {s}: {e}")));
    let mut next = || {
        v.next()
            .unwrap_or(Err("eqrhs: too few numbers".to_string()))
    };
    let dim = DD::new(next()?, next()?);
    let m = next()? as usize;
    if m != 8 * B {
        return Err(format!("eqrhs: M {m} is not {}", 8 * B));
    }
    let x = next()?;
    let mu = DV::splat(DD::new(next()?, next()?));
    let mut eq = Rt::<B>::new(dim, 1, 1, x, x);
    eq.wvar = w;
    let mut work = Work::<DV, B>::new(NF, 12, 1);
    for f in 0..NF {
        let (mut hi, mut lo) = (vec![0.0; m], vec![0.0; m]);
        for j in 0..m {
            (hi[j], lo[j]) = (next()?, next()?);
        }
        work.c[f][0] = Fl::load(&hi, &lo);
    }
    eq.taylor_coeffs(x, &[mu], &mut work);
    for f in 0..NF {
        for j in 0..m {
            let d = work.c[f][1].get(j);
            println!("{f} {j} {:?} {:?}", d.hi, d.lo);
        }
    }
    Ok(())
}
