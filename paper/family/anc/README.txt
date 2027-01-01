solution_harmonics.csv: the paper's solutions k = 1 to 6 in D = 4 (k = 1 is Choptuik's) as Fourier series.
example.py (Python and numpy): sums the series, prints them, checks them. Run: python3 example.py

COLUMNS (lines that start with # are comments)
  solution   k              period   the paper's Delta of that solution
  function   center, cone or radius       n        harmonic: odd for center and cone, even for radius
  cos_part, sin_part        f(s) = sum over n of cos_part cos(2 pi n s/Delta) + sin_part sin(2 pi n s/Delta)

DEFINITIONS
  T = -t is the time left: t < 0 is the proper time at the center, t = 0 the singularity.
  s = -ln T labels the outgoing radial light ray that leaves the center at time T. (s is not the paper's u.)
  center(s) = phi where the ray leaves the center
  cone(s)   = phi where the ray meets the past light cone of the singularity
  radius(s) = r_c / T, with r_c the area radius of that point
  s = 0 where center passes zero upward. This sets the unit of length (T and r_c are in it, c = 1).
  After s -> s + Delta/2, center and cone change sign and radius repeats.
  phi is as in the paper, G_ab = 4 (d_a phi d_b phi - g_ab (d phi)^2/2): sqrt(2 pi G) times the usual field.

ACCURACY: estimates, not bounds: largest difference over a period between two computations. radius is relative.
  k          1       2       3       4       5       6
  Delta    7e-14   2e-12   2e-11   4e-11   8e-10   2e-12
  center   9e-12   7e-10   2e-9    2e-7    3e-9    4e-9
  cone     4e-8    5e-9    3e-9    2e-8    2e-10   2e-10
  radius   3e-13   3e-11   6e-11   2e-8    2e-10   3e-10
  Their derivatives in s: at most 3e-6 (center, k = 4), otherwise 2e-7.

ON THE CONE. Metric ds^2 = -g gbar du^2 - 2 g du dr + r^2 dOmega^2, u = proper time at the center,
g = 1 there, gbar = mean of g from 0 to r. With mu = 2m/r and p = d phi/d ln r, both taken along the cone:
  d mu/d ln r = 2 p^2 (1 - mu) - mu     (one periodic solution)
  dr_c/dT = radius - d radius/ds = gbar/2 >= 1/2     (1/2 in flat space)
  a = average of (1 - 2 mu)/(1 - mu) over ln r along one period of the cone; 1/a is in the paper's table of the six

START OF A NEWTON ITERATION, in the paper's variables at the center: omega = 2 pi/Delta, theta = omega s,
  Y(0, theta) = 2 sqrt(2) d center/ds     (Y = 2 sqrt(n) |t| (d phi/dt)/c with n = 2, c = 1)
The paper's data at the cone (u there and the field, against theta) are not in the file: t at a point of the
cone is not the T of its ray, and relating them needs the metric inside. In the coordinates (u, r) above the
data apply directly: phi(u, 0) = center, phi(u, r_c) = cone, r_c = -u radius, all at s = -ln(-u).

example.py checks Delta and 1/a against the paper, the sign change, and dr_c/dT >= 1/2. It does not check
that center belongs to the same solution as cone and radius: that takes the equations inside the cone.
