function q = scarpi_talbot_inverse(kind, t, alpha1, alpha2, c, omega, N)
%SCARPI_TALBOT_INVERSE Talbot inversion for Scarpi benchmark kernels.
%
% If N is a vector, the output is numel(t)-by-numel(N), with one column per
% Talbot node count. If N is scalar, the output has the same shape as t.

original_size = size(t);
t = t(:);
N = N(:).';

values = zeros(numel(t), numel(N));

for m = 1:numel(N)
    values(:, m) = invert_one_N(kind, t, alpha1, alpha2, c, omega, N(m));
end

if isscalar(N)
    q = reshape(values, original_size);
else
    q = values;
end

end

function q = invert_one_N(kind, t, alpha1, alpha2, c, omega, N)

q = zeros(size(t));
idx = t > 0;

if ~any(idx)
    return
end

a     = 0.5017;
mu    = 0.6407;
sigma = 0.6122;
nu    = 0.2645;

k  = 0:N-1;
th = -pi + (k + 0.5) * (2*pi/N);

cot_mu_th  = cot(mu * th);
csc2_mu_th = 1 ./ sin(mu * th).^2;
kind = lower(char(kind));

for j = find(idx).'
    tj = t(j);

    s = (N / tj) .* (a .* th .* cot_mu_th - sigma + 1i * nu .* th);

    ds_dth = (N / tj) .* ...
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

    terms = exp(s .* tj) .* Qs .* ds_dth;
    q(j) = real(compensated_sum(terms) / (1i * N));
end

end

function total = compensated_sum(values)

total = complex(0);
correction = complex(0);
for k = 1:numel(values)
    increment = values(k) - correction;
    updated = total + increment;
    correction = (updated - total) - increment;
    total = updated;
end

end
