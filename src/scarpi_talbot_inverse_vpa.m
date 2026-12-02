function q = scarpi_talbot_inverse_vpa(kind, t, alpha1, alpha2, c, omega, N, ndigits)
%SCARPI_TALBOT_INVERSE_VPA Multiprecision Talbot inversion using vpa.
%
% Example:
%   q60 = scarpi_talbot_inverse_vpa('qomega', 100, 0.3, 0.9, 1e-2, 5e-2, [32 64 96 128], 60);

if nargin < 8
    ndigits = 60;
end

oldDigits = digits;
digits(ndigits);
cleanupObj = onCleanup(@() digits(oldDigits));

original_size = size(t);
t = t(:);
N = N(:).';

values = sym(zeros(numel(t), numel(N)));

for m = 1:numel(N)
    values(:, m) = invert_one_N_vpa(kind, t, alpha1, alpha2, c, omega, N(m), ndigits);
end

if isscalar(N)
    values = reshape(values, original_size);
end

q = values;

end


function q = invert_one_N_vpa(kind, t, alpha1, alpha2, c, omega, N, ndigits)

digits(ndigits);

q = sym(zeros(size(t)));

idx = t > 0;
if ~any(idx)
    return
end

a     = vpa('0.5017');
mu    = vpa('0.6407');
sigma = vpa('0.6122');
nu    = vpa('0.2645');

alpha1 = vpa(alpha1);
alpha2 = vpa(alpha2);
c      = vpa(c);
omega  = vpa(omega);

Nv = vpa(N);
piV = vpa(pi);

k  = vpa(0:N-1);
th = -piV + (k + vpa(1)/2) .* (2*piV/Nv);

x = mu .* th;

cot_mu_th  = cot(x);
csc2_mu_th = 1 ./ sin(x).^2;

kind = lower(char(kind));

for jj = find(idx).'
    tj = vpa(t(jj));

    s = (Nv / tj) .* ...
        (a .* th .* cot_mu_th - sigma + 1i * nu .* th);

    ds_dth = (Nv / tj) .* ...
        (a .* (cot_mu_th - mu .* th .* csc2_mu_th) + 1i * nu);

    bs = (alpha2 * c + alpha1 .* s) ./ (s + c);

    switch kind
        case 'q1'
            Qs = exp(-(bs + 1) .* log(s));

        case {'qomega', 'q_omega'}
            Qs = exp((bs - 1) .* log(s)) ./ (s + omega);

        otherwise
            error('Unknown Scarpi inverse kind: %s', kind);
    end

    q(jj) = real(sum(exp(s .* tj) .* Qs .* ds_dth) / (1i * Nv));
end

end