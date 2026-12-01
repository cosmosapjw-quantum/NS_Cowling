# External multicomponent bridge: executable scope

We run the unmodified constitutive functions and radial evolution engine from Giovanni Camelio's MIT-licensed hydro-bulk-1D, commit `3ad939d99656025fb878c8f2da44d9d2dc2365ff`. Attribution, license and source bytes are retained under `external/hydro_bulk_1d`. The two supplied oscillation parameter files are copied into isolated run directories; only species count, resolution, duration, verbosity and output names are changed by the adapter.

The matched constitutive benchmark uses the published model EOS at rho=2 rho_n and entropy per baryon 0.04. This is distinct from the Internal11 SFHo state. C functions supply the equilibrium fractions, stiffness weights and reaction coefficients. In code units c=G=M_sun=k_B=1, `SEC` converts inverse code time to s^-1.

For independent fractions deltaY_i and fractional compression q, use

`deltaYdot_i = lambda_i (Yeq_i q - deltaY_i)`

and `Pi = sum A_i (q - deltaY_i/Yeq_i)`. Thus RKTE's supplied-state realization has `K_f=sum A_i`, `C_i=-A_i/Yeq_i`, `D_i=lambda_i Yeq_i`, `L=-diag(lambda_i)`. Its transfer function is exactly `H(z)=sum A_i z/(z+lambda_i)`.

The one-stress comparator fixes both the total strength and zero-frequency viscosity, so `lambda_eff=sum A_i / sum(A_i/lambda_i)`. For two strengths a,b and rates r,s, direct rational simplification gives

`H2-H1 = -a b (r-s)^2 z^2 / ((z+r)(z+s)(a s (z+r)+b r (z+s)))`.

This established multiple-relaxation mechanism is a matched implementation benchmark, not a new physical discovery. Positive strengths and unequal rates give a concrete frequency-dependent discrepancy. Neither a static-viscosity fit nor a single relaxation time removes this discrepancy.

Actual constitutive results: one fraction agrees to 4.54e-16 of total strength. Two fractions yield lambda_e=595.944826 s^-1 and lambda_mu=145.280082 s^-1, while the one-stress rate is 370.612454 s^-1. On the declared 1001-frequency diagnostic domain the maximum modulus difference is 0.135888429 of total strength, at angular frequency 511.189664 s^-1. RKTE's state-space realization matches the upstream-coefficient response to 4.01e-16. The temperature is 0.719294013 MeV, and these are the upstream modified-muon model fractions Ye=Ymu=0.114.

Four actual spherical evolutions (MF/MC at 128 and 256 cells, 4 ms) completed. The baryon drift at 256 cells is below 1.24e-9, but central-density resolution differences 1.58–1.69% exceed the MF/MC difference 0.1791% at that resolution. Therefore these runs qualify execution and interoperability only; they do not establish a converged global difference or SFHo damping accuracy. No extra refinement campaign is opened. Neutrino transport and full SFHo multi-lepton evolution remain unimplemented.

References: Camelio et al., Phys. Rev. D 107, 103031 and 103032 (2023), https://arxiv.org/abs/2204.11810; code https://github.com/giovannicamelio/hydro-bulk-1D; Zenodo 10.5281/zenodo.6478022.
