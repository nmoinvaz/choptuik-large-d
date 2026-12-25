#!/bin/bash
# make fault copies F1..F8 of F0, one edit each
set -e
cd "$HOME/Source/out-1328rev/faults"
mk() { n=$1; file=$2; old=$3; new=$4
  mkdir -p "$n"; cp -r F0/Cargo.toml F0/Cargo.lock F0/src "$n"/
  python3 - "$n/src/$file" "$old" "$new" <<'PY'
import sys
p,o,n=sys.argv[1:]
s=open(p).read()
assert s.count(o)==1,(p,o,s.count(o))
open(p,'w').write(s.replace(o,n))
PY
}
mk F1 eqs.rs 'mulp(n3) - (uu - vv).mul_pwr2(0.5)' 'mulp(n3) - (uu + vv).mul_pwr2(0.5)'
mk F2 eqs.rs '{ n3 * n2 };' '{ n3 * T::P::from_f64(2.0) };'
mk F3 main.rs 'g(z[0].len() - 1).mul_f(2.0)' 'g(z[0].len() - 1)'
mk F4 eqs.rs 'let k4 = mf - (mf - *m2).mulp(n2)' 'let k4 = mf - (mf + *m2).mulp(n2)'
mk F5 eqs.rs 'let r4 = cs(s4, s2, k) - cs(d4, d2, k);' 'let r4 = cs(s4, s2, k) + cs(d4, d2, k);'
mk F6 eqs.rs '(ww - ws.mul_pwr2(2.0)).mulp(n3)' '(ww - ws.mul_pwr2(4.0)).mulp(n3)'
mk F7 eqs.rs 'c.mulp(T::P::one() / n3)).sqrt() - h' 'c.mulp(T::P::one() / n2)).sqrt() - h'
mk F8 main.rs 'a = a + g(s.m + j);' 'a = a + g(j);'
