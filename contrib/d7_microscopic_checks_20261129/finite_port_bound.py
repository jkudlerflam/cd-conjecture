"""Conservative finite-port spectral bound on two compatible cells with one open port."""
from fractions import Fraction as F
import json
import math
from pathlib import Path


def evaluate(n, g, port, delta_low, clock_gap_low, alpha4_low, alpha4_high,
             background_bound, slow_slope):
    """Use rational lower bounds on gaps and upper bounds on every perturbation."""
    b = n+1
    tau_low = port**2 * g**2 * alpha4_low
    tau_high = port**2 * g**2 * alpha4_high
    h = 2*b*tau_high*background_bound
    port_squared = 2*port**2
    delta = 2*(delta_low-abs(g))
    assert delta > 2*h and delta_low-abs(g) > 2*h
    zeta = h + port_squared/(delta-2*h)
    assert clock_gap_low > zeta+h
    error = (port_squared*(h+zeta)/(delta*(delta-2*h))
             + zeta**2/(clock_gap_low-zeta-h))
    a = lambda ell: 2*(1-math.cos(math.pi/(ell+1)))
    d = lambda ell: (ell+1)*a(ell)-ell*a(ell+1)
    nu = 2-(d(b-1)+d(b))/2
    sigma = (a(b-1)-2*a(b)+a(b+1))/2
    gamma = sigma/(b+1)
    epsilon_upper = tau_high*background_bound
    selection_margin = sigma*(1-float(epsilon_upper)/gamma)-2*math.sqrt(2)*float(port)
    assert selection_margin > 0
    return dict(n=n, g=str(g), port=str(port), code_dimension=4**n,
                alpha4_bounds=[str(alpha4_low),str(alpha4_high)],
                delta_active_head_lower=str(delta_low), W_clock_gap_lower=str(clock_gap_low),
                physical_weak_density_multiplier_upper=str(background_bound),
                tau_bounds=[float(tau_low),float(tau_high)],
                normalized_ordered_energy_error_upper=float(error/tau_low),
                normalized_gap_error_upper=float(2*error/tau_low),
                physical_energy_error_upper=float(error),
                energy_error_over_readout_slope_upper=float(error/tau_low/F(slow_slope)),
                reference_lower_value_for_slow_slope=slow_slope,
                compatible_ring_selector=dict(nu=nu,sigma=sigma,gamma=gamma,
                                              wrong_cell_margin=selection_margin))


def main():
    cases = []
    # At n=3 the W gap is exactly one and alpha^4=(3-sqrt(5))/40.
    for g,port in [(F(1,10000),F(1,10**10)), (F(1,1000),F(1,10**9))]:
        cases.append(evaluate(3,g,port,F(".3819"),F(1),F(".01909"),F(".01910"),
                              F(".102"),"0.0000012"))
    # With the first mass-two n=4 seed, max diagonal field plus max |swap| < .154.
    cases.append(evaluate(4,F(1,10**6),F(1,10**15),F(".2679"),F(".732"),
                          F(1,144),F(1,144),F(".154"),"0.0000000000716"))
    cases[-1]["controls"] = "first mass-two seed"
    cases.append(evaluate(4,F(1,10**4),F(1,10**13),F(".2679"),F(".732"),
                          F(1,144),F(1,144),F(".154"),"0.0000000000733"))
    cases[-1]["controls"] = "retuned_n4.json, common density increment 1e-10"
    dest = Path(__file__).with_suffix(".json")
    dest.write_text(json.dumps(cases,indent=2)+"\n")


if __name__ == "__main__":
    main()
