import sys
import numpy as np
from q_schrodinger.lentz_solver import (
    build_q_grid,
    solve_eigenvalue_lentz,
    matrix_condition_number,
)


def get_bounded_float(
    prompt: str,
    low: float,
    high: float,
    inclusive_low: bool = False,
    inclusive_high: bool = False,
) -> float:
    """Prompt the user until a valid floating-point number inside the specified interval is entered."""
    low_sym = "[" if inclusive_low else "("
    high_sym = "]" if inclusive_high else ")"

    while True:
        raw = input(f"{prompt} in {low_sym}{low}, {high}{high_sym}: ").strip()
        try:
            val = float(raw)
        except ValueError:
            print(f"  [Error] '{raw}' is not a valid real number. Try again.")
            continue

        if np.isnan(val) or np.isinf(val):
            print("  [Error] Finite value required.")
            continue

        low_ok = (val >= low) if inclusive_low else (val > low)
        high_ok = (val <= high) if inclusive_high else (val < high)

        if low_ok and high_ok:
            return val
        print(f"  [Out of Range] Value must lie in {low_sym}{low}, {high}{high_sym}.")


def get_menu_choice(prompt: str, valid_options: tuple[int, ...]) -> int:
    """Prompt the user until a valid integer option is selected."""
    while True:
        raw = input(f"{prompt} {valid_options}: ").strip()
        try:
            choice = int(raw)
            if choice in valid_options:
                return choice
        except ValueError:
            pass
        print(f"  [Invalid Choice] Enter one of {valid_options}.")


def main() -> None:
    print("=== Interactive Ramanujan q-Schrodinger Spectral Solver ===\n")

    print("Select Potential Type:")
    print("  1: Coulomb Potential       V(r) = -Z / r")
    print("  2: Efimov Inverse-Square   V(r) = -(s0^2 + 1/4) / (2 * r^2)")
    pot_type = get_menu_choice("Enter potential choice", (1, 2))

    q = get_bounded_float(
        "Enter geometric grid ratio q (closer to 1.0 gives finer mesh)",
        low=0.5,
        high=0.99999,
        inclusive_low=False,
        inclusive_high=True,
    )
    r_min = get_bounded_float(
        "Enter inner cutoff radius r_min",
        low=1e-8,
        high=1.0,
        inclusive_low=True,
        inclusive_high=False,
    )
    r_max = get_bounded_float(
        "Enter outer cutoff radius r_max",
        low=max(10.0, r_min * 100.0),
        high=1e6,
        inclusive_low=False,
        inclusive_high=True,
    )

    r = build_q_grid(r_min=r_min, r_max=r_max, q=q)
    if len(r) < 10:
        print("[Abort] Grid has fewer than 10 nodes. Increase q or r_max/r_min ratio.")
        sys.exit(1)

    if pot_type == 1:
        z_charge = get_bounded_float(
            "Enter nuclear charge Z", low=0.1, high=100.0, inclusive_low=True, inclusive_high=True
        )
        l_ang = get_menu_choice("Enter orbital angular momentum quantum number l", (0, 1, 2, 3))
        v_eff = -z_charge / r + (l_ang * (l_ang + 1)) / (2.0 * r**2)
    else:
        s0 = get_bounded_float(
            "Enter Efimov scale parameter s0", low=0.1, high=10.0, inclusive_low=True, inclusive_high=True
        )
        alpha = 0.5 * (s0**2 + 0.25)
        v_eff = -alpha / (r**2)

    print("\nSpecify Energy Search Bracket [E_low, E_high] (must be negative for bound states):")
    e_low = get_bounded_float("Enter lower energy bound E_low", low=-1e4, high=-1e-12)
    e_high = get_bounded_float(
        "Enter upper energy bound E_high", low=e_low, high=-1e-15, inclusive_low=False, inclusive_high=True
    )

    print(f"\nRunning solver on N = {len(r)} exponential grid nodes...")
    try:
        eigenvalue = solve_eigenvalue_lentz(r, q, v_eff, (e_low, e_high))
        print(f"  -> Converged Bound-State Eigenvalue E = {eigenvalue:.15f}")
    except ValueError as err:
        print(f"  [Bracket Error] No sign change of F(E) in [{e_low}, {e_high}]: {err}")
        sys.exit(1)

    if len(r) <= 5000:
        kappa = matrix_condition_number(r, q, v_eff)
        print(f"  -> Equivalent Tridiagonal Matrix Condition Number kappa_2(A_q) = {kappa:.4e}")
    else:
        print("  -> Skipping O(N^3) matrix condition number check (N > 5000).")


if __name__ == "__main__":
    main()
