# 2HDMC reference data

## `2HDMC-scan-mA-no-running.txt`

Columns: `mA`, 1-loop contribution, 2-loop contribution to a_mu from
2HDMC 1.8.0, `Constraints::delta_amu()`.

Parameters: type II, `set_param_phys(125, 400, mA, 440, 0.999, 0, 0,
40000, 3)`, i.e. mh = 125, mH = 400, mHp = 440, sin(beta - alpha) =
0.999, lambda_6 = lambda_7 = 0, m12^2 = 40000, tan(beta) = 3, with
the default SM parameters of 2HDMC.

The 2-loop contribution (photonic Barr-Zee diagrams with h, H and A)
has been calculated without any running of the quark masses.  For
this, 2HDMC 1.8.0 has been modified with
[`2HDMC-1.8.0-no-running.patch`](2HDMC-1.8.0-no-running.patch)
(apply with `patch -p1 < 2HDMC-1.8.0-no-running.patch` in the 2HDMC
source directory):

1. `THDM::get_coupling_huu()`: the rescaling of `ku` and `ru` by
   `mrun/mp` has been disabled.

2. `THDM::get_coupling_hdd()`: the rescaling of `kd` and `rd` by
   `mrun/mp` has been disabled.

3. `Constraints::delta_amu()`: in the 2-loop part, the running quark
   mass `mrun` (in the prefactor and in `x = (mrun/mh)^2`) has been
   replaced by the quark pole mass `sm.get_dmass_pole(i)` and
   `sm.get_umass_pole(i)`, respectively.

The 1-loop contribution is not affected by these modifications.
With the patched 2HDMC, `delta_amu()` reproduces the sum of both
columns exactly.
Note: 2HDMC takes only half of the charged Higgs 1-loop contribution
into account, because it uses `max(|CS|,|CP|)` for the H+ coupling.

## `2HDMC-scan-mA-with-running.txt`

Columns: `mA`, sum of 1-loop and 2-loop contributions, with the
running quark masses of 2HDMC, same parameters as above.  These data
cannot be reproduced exactly with 2HDMC 1.8.0 (deviation 3e-14 to
6e-14).
