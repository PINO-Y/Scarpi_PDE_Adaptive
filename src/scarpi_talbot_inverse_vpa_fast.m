function q = scarpi_talbot_inverse_vpa_fast( ...
    kind, t, alpha1, alpha2, c, omega, N, ndigits, chunk_size)
%SCARPI_TALBOT_INVERSE_VPA_FAST Vectorized multiprecision Talbot inversion.

if nargin < 8 || isempty(ndigits)
    ndigits = 50;
end
if nargin < 9 || isempty(chunk_size)
    chunk_size = 256;
end

old_digits = digits;
digits(ndigits);
cleanup = onCleanup(@() digits(old_digits));

original_size = size(t);
t = t(:);
q = sym(zeros(size(t)));
positive = find(t > 0);
if isempty(positive)
    q = reshape(q, original_size);
    return;
end

a = vpa('0.5017');
mu = vpa('0.6407');
sigma = vpa('0.6122');
nu = vpa('0.2645');
Nv = vpa(N);
theta = -vpa(pi) + (vpa(0:N-1) + vpa(1)/2) .* (2*vpa(pi)/Nv);
cot_mu_theta = cot(mu .* theta);
csc2_mu_theta = 1 ./ sin(mu .* theta).^2;
contour = Nv .* ...
    (a .* theta .* cot_mu_theta - sigma + 1i * nu .* theta);
contour_derivative = Nv .* ...
    (a .* (cot_mu_theta - mu .* theta .* csc2_mu_theta) + 1i * nu);
exponential = exp(contour);
kind = lower(char(kind));

for first = 1:chunk_size:numel(positive)
    local_indices = positive(first:min(first + chunk_size - 1, numel(positive)));
    times = vpa(t(local_indices));
    s = contour ./ times;
    ds_dtheta = contour_derivative ./ times;
    bs = (vpa(alpha2)*vpa(c) + vpa(alpha1).*s) ./ (s + vpa(c));
    switch kind
        case 'q1'
            transform = exp(-(bs + 1) .* log(s));
        case {'qomega', 'q_omega'}
            transform = exp((bs - 1) .* log(s)) ./ (s + vpa(omega));
        otherwise
            error('Unknown Scarpi inverse kind: %s', kind);
    end
    q(local_indices) = real(sum( ...
        exponential .* transform .* ds_dtheta, 2) / (1i*Nv));
end

q = reshape(q, original_size);
clear cleanup

end
