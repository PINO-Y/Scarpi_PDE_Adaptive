function [w, info] = CQ_weights_VO_Scarpi_2new(al1, al2, c, h, N, method, opts)
%CQ_WEIGHTS_VO_SCARPI_2NEW Recover Scarpi BE-CQ weights by Cauchy-FFT.
%
% Stable Cauchy-FFT computation of CQ weights for the Scarpi exponential
% variable-order fractional integral kernel
%
%   psi_hat(s) = s^{-(al2*c + al1*s)/(c+s)}.
%
% The CQ generating function is
%
%   Psi_h(xi) = psi_hat(delta(xi)/h).
%
% Method:
%   'BE'   : delta(xi) = 1 - xi
%
% Output:
%   w    : row vector [w_0, ..., w_N]
%   info : diagnostics

    if nargin < 6 || isempty(method)
        method = 'BE';
    end

    if nargin < 7 || isempty(opts)
        opts = struct();
    end

    opts = set_default_opts(opts);

    validateattributes(al1, {'numeric'}, {'scalar','>',0,'<',1});
    validateattributes(al2, {'numeric'}, {'scalar','>',0,'<',1});
    validateattributes(c,   {'numeric'}, {'scalar','positive'});
    validateattributes(h,   {'numeric'}, {'scalar','positive'});
    validateattributes(N,   {'numeric'}, {'scalar','integer','nonnegative'});

    method = upper(char(string(method)));
    if ~strcmp(method, 'BE')
        error('This BE-CQ weight routine only supports method = ''BE''.');
    end
    delta = @(xi) 1 - xi;

    tau  = opts.tol;
    Fs   = opts.Fs;
    epsm = eps;
    logh = log(h);

    % CQ generating function:
    %
    % Psi_h(xi)
    % =
    % exp( - ((al2*c*h + al1*delta(xi))/(c*h + delta(xi)))
    %          * (Log(delta(xi)) - log(h)) ).
    %
    % MATLAB log is the principal complex logarithm.
    Psi_h = @(xi) exp( - ((al2*c*h + al1*delta(xi)) ./ (c*h + delta(xi))) ...
                        .* (log(delta(xi)) - logh) );

    % ------------------------------------------------------------
    % Step 1. Choose outer radius r.
    % ------------------------------------------------------------
    r = opts.r;

    if ~(isfinite(r) && r > 0 && r < 1)
        r = 0.95;
    end

    if opts.strict_h_condition
        rmax = 1 - opts.h_safety*h;
        if rmax <= 0
            error('h is too large to enforce h < 1-r.');
        end
        r = min(r, rmax);
    end

    r = min(max(r, opts.r_min), opts.r_max);

    % ------------------------------------------------------------
    % Step 2. Estimate M_r on |xi|=r.
    % ------------------------------------------------------------
    % Use the sampled circle maximum rather than the single value abs(Psi_h(r)).
    Mr = sample_circle_max(Psi_h, r, opts.Mcircle_samples);

    if ~(isfinite(Mr) && Mr > 0)
        error('Invalid M_r on |xi|=r. Try smaller r or inspect parameters.');
    end

    % ------------------------------------------------------------
    % Step 3. Choose rho by round-off balancing.
    % ------------------------------------------------------------
    if N == 0
        rho = min(0.5, 0.5*r);
    else
        arg = Fs*tau/(Mr*epsm);

        if isfinite(arg) && arg > 1
            rho = exp(-(1/N)*log(arg));
        else
            % If arg <= 1, formula gives rho >= 1.
            % Fall back to rho^{-N} = exp(0.5).
            rho = exp(-0.5/N);
        end
    end

    rho = min(max(rho, opts.rho_min), opts.rho_max);

    if rho >= r
        if opts.strict_h_condition
            rho = 0.8*r;
        else
            r_new = 0.5*(rho + 1);
            r = min(r_new, opts.r_max);

            if rho >= r
                rho = 0.8*r;
            end

            % Recompute M_r if r changed.
            Mr = sample_circle_max(Psi_h, r, opts.Mcircle_samples);
        end
    end

    if ~(0 < rho && rho < r && r < 1)
        warning('Invalid rho/r after adaptive choice. Falling back.');
        rho = exp(-0.5/max(N,1));
        r   = min(opts.r_max, 0.5*(rho + 1));

        if rho >= r
            rho = 0.8*r;
        end

        Mr = sample_circle_max(Psi_h, r, opts.Mcircle_samples);
    end

    % ------------------------------------------------------------
    % Step 4. Branch-cut safety check.
    % ------------------------------------------------------------
    if opts.branch_check
        check_branch_safety(delta, rho, r, opts.branch_samples, method);
    end

    % ------------------------------------------------------------
    % Step 5. Estimate M_rho / M_r for discretization bound.
    % ------------------------------------------------------------
    % The strip-bound lower boundary maps to |xi|=r. Hence the circle
    % maximum is the natural practical bound.
    a = log(r/rho);
    Mrho = sample_circle_max(Psi_h, r, opts.Mstrip_samples);

    if ~(isfinite(Mrho) && Mrho > 0)
        error('Invalid M_{r,rho} estimate on |xi|=r.');
    end

    % ------------------------------------------------------------
    % Step 6. Choose initial L from the discretization bound.
    % ------------------------------------------------------------
    logRatio = log(r) - log(rho);

    if ~(isfinite(logRatio) && logRatio > 0)
        error('Invalid log(r/rho). Need 0 < rho < r < 1.');
    end

    % Bound uses worst index n=N:
    %
    % |w_N - w_N^(rho,L)|
    % <= Mrho*rho^{-N}/((r/rho)^L - 1).
    logA = log(Mrho) - N*log(rho);

    Lmin_real = log1pexp(logA - log(tau)) / logRatio;
    L = ceil(Lmin_real);

    L = max(L, opts.min_oversampling*(N+1));

    if opts.use_power_of_two
        L = 2^nextpow2(L);
    end

    L_initial = L;

    % ------------------------------------------------------------
    % Step 7. Compute weights and perform L-doubling check.
    % ------------------------------------------------------------
    [wL_complex, badL] = compute_weights_fft(Psi_h, rho, L, N);

    if badL
        error('Psi_h produced NaN/Inf on |xi|=rho with L=%d.', L);
    end

    doubling_passed = false;
    fft_check_relerr = NaN;
    fft_check_l1_abserr = NaN;
    fft_check_linf_abserr = NaN;
    L_check_coarse = NaN;
    L_check_fine = NaN;
    num_doublings = 0;

    if opts.do_doubling_check
        for q = 1:opts.max_doublings

            L2 = 2*L;
            [w2L_complex, bad2L] = compute_weights_fft(Psi_h, rho, L2, N);

            if bad2L
                error('Psi_h produced NaN/Inf on |xi|=rho with L=%d.', L2);
            end

            check_difference = w2L_complex - wL_complex;
            denom = max(norm(w2L_complex, inf), realmin);
            fft_check_relerr = norm(check_difference, inf) / denom;
            fft_check_l1_abserr = sum(abs(check_difference));
            fft_check_linf_abserr = norm(check_difference, inf);
            L_check_coarse = L;
            L_check_fine = L2;

            if fft_check_relerr <= opts.tau_check
                doubling_passed = true;

                % Return the higher-resolution weights.
                L = L2;
                w_complex = w2L_complex;
                break;
            else
                L = L2;
                wL_complex = w2L_complex;
                num_doublings = num_doublings + 1;
            end
        end

        if ~doubling_passed
            error('CQ_weights_VO_Scarpi_2new:DoublingNotConverged', ...
                ['L-doubling check did not reach tau_check = %.3e. ', ...
                 'Final relative difference = %.3e.'], ...
                opts.tau_check, fft_check_relerr);
        end

    else
        w_complex = wL_complex;
        doubling_passed = true;
    end

    % ------------------------------------------------------------
    % Step 8. Real projection and imaginary residue check.
    % ------------------------------------------------------------
    imag_rel = norm(imag(w_complex), inf) / max(norm(real(w_complex), inf), realmin);

    if opts.force_real
        if imag_rel > opts.imag_tol
            warning('Non-negligible imaginary residue in weights: %.3e.', imag_rel);
        end
        w = real(w_complex);
    else
        w = w_complex;
    end

    w = reshape(w, 1, []);

    % ------------------------------------------------------------
    % Step 9. Diagnostics.
    % ------------------------------------------------------------
    info = struct();
    info.method = method;
    info.rho = rho;
    info.r = r;
    info.a = a;
    info.L_initial = L_initial;
    info.L_final = L;
    info.tol = tau;
    info.tau_check = opts.tau_check;
    info.Fs = Fs;
    info.Mr = Mr;
    info.Mrho = Mrho;
    info.logA = logA;
    info.Lmin_real = Lmin_real;
    info.logRatio = logRatio;
    info.roundoff_bound_heuristic = safe_exp_log(log(Mr) - N*log(rho) + log(epsm));
    info.disc_bound_at_N = disc_bound_logsafe(Mrho, rho, N, L, logRatio);
    info.fft_check_relerr = fft_check_relerr;
    info.fft_check_l1_abserr = fft_check_l1_abserr;
    info.fft_check_linf_abserr = fft_check_linf_abserr;
    info.L_check_coarse = L_check_coarse;
    info.L_check_fine = L_check_fine;
    info.doubling_passed = doubling_passed;
    info.num_doublings = num_doublings;
    info.imag_rel = imag_rel;
end


% ============================================================
% Helper functions
% ============================================================

function opts = set_default_opts(opts)
    if ~isfield(opts, 'tol'),                opts.tol = 1e-12; end
    if ~isfield(opts, 'Fs'),                 opts.Fs = 0.01; end

    % r close to one is efficient but may be less conservative.
    if ~isfield(opts, 'r'),                  opts.r = 0.9995; end
    if ~isfield(opts, 'r_min'),              opts.r_min = 0.2; end
    if ~isfield(opts, 'r_max'),              opts.r_max = 0.999999; end

    if ~isfield(opts, 'rho_min'),            opts.rho_min = 1e-14; end
    if ~isfield(opts, 'rho_max'),            opts.rho_max = 0.999999; end

    if ~isfield(opts, 'strict_h_condition'), opts.strict_h_condition = false; end
    if ~isfield(opts, 'h_safety'),           opts.h_safety = 1.1; end

    if ~isfield(opts, 'branch_check'),       opts.branch_check = true; end
    if ~isfield(opts, 'branch_samples'),     opts.branch_samples = 4096; end

    if ~isfield(opts, 'Mcircle_samples'),    opts.Mcircle_samples = 4096; end
    if ~isfield(opts, 'Mstrip_samples'),     opts.Mstrip_samples = 4096; end

    if ~isfield(opts, 'min_oversampling'),   opts.min_oversampling = 16; end
    if ~isfield(opts, 'use_power_of_two'),   opts.use_power_of_two = true; end

    % Actual L-doubling check.
    if ~isfield(opts, 'do_doubling_check'),  opts.do_doubling_check = true; end
    if ~isfield(opts, 'tau_check'),          opts.tau_check = 1e-11; end
    if ~isfield(opts, 'max_doublings'),      opts.max_doublings = 4; end

    if ~isfield(opts, 'force_real'),         opts.force_real = true; end
    if ~isfield(opts, 'imag_tol'),           opts.imag_tol = 1e-10; end
end


function M = sample_circle_max(F, radius, m)
    theta = 2*pi*(0:m-1)/m;
    z = radius * exp(1i*theta);
    vals = F(z);

    if any(~isfinite(vals))
        M = NaN;
    else
        M = max(abs(vals));
    end
end


function [w, bad] = compute_weights_fft(Psi_h, rho, L, N)
    k  = 0:L-1;
    xi = rho * exp(2i*pi*k/L);

    vals = Psi_h(xi);

    bad = any(~isfinite(vals));

    if bad
        w = NaN(1, N+1);
        return;
    end

    coeffs = fft(vals)/L;

    n = 0:N;
    w = rho.^(-n) .* coeffs(1:N+1);
    w = reshape(w, 1, []);
end


function y = log1pexp(x)
    if x > 50
        y = x;
    elseif x < -50
        y = exp(x);
    else
        y = log1p(exp(x));
    end
end


function val = safe_exp_log(logval)
    if logval > log(realmax)
        val = Inf;
    elseif logval < log(realmin)
        val = 0;
    else
        val = exp(logval);
    end
end


function bnd = disc_bound_logsafe(Mrho, rho, N, L, logRatio)
    % Computes:
    %
    % Mrho*rho^{-N}/((r/rho)^L - 1)
    %
    % with log-safe arithmetic.
    log_num = log(Mrho) - N*log(rho);
    x = L*logRatio;

    if x > 50
        % log(exp(x)-1) ~ x.
        log_den = x;
    else
        log_den = log(expm1(x));
    end

    bnd = safe_exp_log(log_num - log_den);
end


function check_branch_safety(delta, rho, r, m, method)
    theta = 2*pi*(0:m-1)/m;

    for rad = [rho, r]
        xi = rad * exp(1i*theta);
        d  = delta(xi);

        if any(~isfinite(d))
            error('delta(xi) produced NaN/Inf on |xi| = %.6g.', rad);
        end

        if min(abs(d)) < 1e-14
            error('delta(xi) is too close to zero on |xi| = %.6g.', rad);
        end

        % MATLAB log uses the principal branch. Its branch cut is the
        % non-positive real axis. For BE with rad < 1 this should not happen
        % theoretically; this is only a numerical safeguard.
        near_negative_real = real(d) <= 0 & ...
            abs(imag(d)) < 1e-12 .* max(1, abs(real(d)));

        if any(near_negative_real)
            warning(['For method %s, delta(xi) is close to the non-positive real axis ', ...
                     'on |xi| = %.6g. Principal log may be branch-sensitive.'], ...
                     method, rad);
        end
    end
end
