use q_lentz_kernel::evaluate_characteristic_f64;
use std::io::{self, Write};

fn read_bounded_f64(prompt: &str, low: f64, high: f64) -> f64 {
    loop {
        print!("{} [{}, {}]: ", prompt, low, high);
        io::stdout().flush().expect("Failed to flush stdout");

        let mut input = String::new();
        if io::stdin().read_line(&mut input).is_err() {
            println!("  [Error] Failed to read input.");
            continue;
        }

        match input.trim().parse::<f64>() {
            Ok(val) if val.is_finite() && val >= low && val <= high => return val,
            _ => println!("  [Out of Range] Enter a finite number between {} and {}.", low, high),
        }
    }
}

fn main() {
    println!("=== Rust Zero-Allocation Interactive q-Schrodinger Solver ===\n");

    let q = read_bounded_f64("Enter geometric grid ratio q", 0.50, 0.99999);
    let r_min = read_bounded_f64("Enter inner radius r_min", 1e-8, 1.0);
    let r_max = read_bounded_f64("Enter outer radius r_max", 10.0, 1e6);
    let z_charge = read_bounded_f64("Enter nuclear charge Z", 0.1, 100.0);
    let mut e_low = read_bounded_f64("Enter lower energy bound E_low", -1000.0, -1e-6);
    let mut e_high = read_bounded_f64("Enter upper energy bound E_high", e_low + 1e-12, -1e-15);

    let n_steps = ((r_min / r_max).ln() / q.ln()).ceil() as usize;
    let n_tot = n_steps + 1;
    let r: Vec<f64> = (0..n_tot).map(|n| r_max * q.powi(n as i32)).collect();
    let v_eff: Vec<f64> = r.iter().map(|&ri| -z_charge / ri).collect();
    let match_idx = (n_tot / 2).clamp(2, n_tot - 3);

    let mut f_low = evaluate_characteristic_f64(e_low, r.as_ptr(), v_eff.as_ptr(), n_tot, q, match_idx);
    let f_high = evaluate_characteristic_f64(e_high, r.as_ptr(), v_eff.as_ptr(), n_tot, q, match_idx);

    if f_low * f_high > 0.0 {
        eprintln!("[Error] F(E) does not change sign in [{}, {}].", e_low, e_high);
        std::process::exit(1);
    }

    for _ in 0..60 {
        let e_mid = 0.5 * (e_low + e_high);
        let f_mid = evaluate_characteristic_f64(e_mid, r.as_ptr(), v_eff.as_ptr(), n_tot, q, match_idx);
        if f_low * f_mid <= 0.0 {
            e_high = e_mid;
        } else {
            e_low = e_mid;
            f_low = f_mid;
        }
    }

    println!("\nGrid Nodes N = {}", n_tot);
    println!("Converged Eigenvalue E = {:.15}", 0.5 * (e_low + e_high));
}
