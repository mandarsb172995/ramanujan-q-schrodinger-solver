function interactive_q_solver()
% INTERACTIVE_Q_SOLVER User-driven bounded-input interface for the O(N) Lentz solver.

    fprintf('=== Interactive Ramanujan q-Schrodinger Spectral Solver ===\n\n');
    fprintf('Select Potential:\n  1: Coulomb V(r) = -Z/r\n  2: Efimov V(r) = -(s0^2 + 1/4)/(2*r^2)\n');

    pot_type = get_bounded_int('Enter potential choice (1 or 2): ', 1, 2);
    q        = get_bounded_real('Enter grid ratio q between 0.50 and 0.99999: ', 0.50, 0.99999);
    r_min    = get_bounded_real('Enter inner radius r_min between 1e-8 and 1.0: ', 1e-8, 1.0);
    r_max    = get_bounded_real(sprintf('Enter outer radius r_max between %.2f and 1e6: ', max(10, 100*r_min)), max(10, 100*r_min), 1e6);

    N = ceil(log(r_min / r_max) / log(q));
    r = r_max * (q .^ (0:N));

    if pot_type == 1
        Z = get_bounded_real('Enter nuclear charge Z between 0.1 and 100.0: ', 0.1, 100.0);
        v_eff = -Z ./ r;
    else
        s0 = get_bounded_real('Enter Efimov parameter s0 between 0.1 and 10.0: ', 0.1, 10.0);
        v_eff = -0.5 * (s0^2 + 0.25) ./ (r.^2);
    end

    e_low  = get_bounded_real('Enter lower energy bracket E_low between -1000 and -1e-10: ', -1000.0, -1e-10);
    e_high = get_bounded_real(sprintf('Enter upper energy bracket E_high between %.6g and -1e-14: ', e_low + 1e-12), e_low + 1e-12, -1e-14);

    denom = (sqrt(q) - 1.0 / sqrt(q))^2;
    scale = -0.5 ./ (r.^2 * denom);
    a = scale * (q^(-0.5));
    c = scale * (q^(0.5));
    b0 = v_eff - (a + c);

    [~, m] = min(v_eff);
    m = max(3, min(N - 2, m));

    obj = @(E) eval_char_func(E, a, b0, c, m);
    if obj(e_low) * obj(e_high) > 0
        error('Characteristic function F(E) does not change sign in [%.6g, %.6g]. Widen bracket.', e_low, e_high);
    end

    E_val = fzero(obj, [e_low, e_high]);
    fprintf('\nGrid Nodes N = %d\nConverged Eigenvalue E = %.15f\n', N + 1, E_val);
end

function val = get_bounded_real(prompt_str, low, high)
    while true
        val = input(prompt_str);
        if isnumeric(val) && isscalar(val) && isreal(val) && isfinite(val) && val >= low && val <= high
            return;
        end
        fprintf('  [Invalid Input] Enter a real number between %.6g and %.6g.\n', low, high);
    end
end

function val = get_bounded_int(prompt_str, low, high)
    while true
        val = input(prompt_str);
        if isnumeric(val) && isscalar(val) && mod(val, 1) == 0 && val >= low && val <= high
            return;
        end
        fprintf('  [Invalid Input] Enter an integer between %d and %d.\n', low, high);
    end
end

function F = eval_char_func(E, a, b0, c, m)
    b = b0 - E;
    tiny = 1e-300;
    w_minus = 0.0;
    for n = 2:m
        d = b(n) + a(n) * w_minus;
        if abs(d) < tiny, d = tiny; end
        w_minus = -c(n) / d;
    end
    f = b(m+1);
    if abs(f) < tiny, f = tiny; end
    C = f; D = 0.0;
    for k = (m+1):(length(b)-2)
        ak = -a(k) * c(k+1);
        bk = b(k+1);
        D = bk + ak * D;
        if abs(D) < tiny, D = tiny; end
        C = bk + ak / C;
        if abs(C) < tiny, C = tiny; end
        D = 1.0 / D;
        f = f * (C * D);
    end
    w_plus = -a(m+1) / f;
    F = b(m) + a(m) * w_minus + c(m) * w_plus;
end
