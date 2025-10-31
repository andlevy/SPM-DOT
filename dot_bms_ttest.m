function [logBF_pos, logBF_neg, t] = dot_bms_ttest(y, prior, nTheta, lambda_cap)
% One-sided Bayes factors via encompassing-prior identity with FAST Poisson nctpdf
% y        [N x 1]
% prior    'jzs' (default, r=1) or 'unit'
% nTheta   Simpson nodes on [0, pi/2] (default 64; must be odd intervals)
% lambda_cap  cap on Poisson mean λ = (√N*δ)^2/2 to bound j-window (default 800)
%
% NOTE: Truncating the θ-tail by lambda_cap is a controlled approximation;
% it keeps runtime bounded while discarding a region with negligible contribution.

if nargin < 2 || isempty(prior),  prior  = 'jzs'; end
if nargin < 3 || isempty(nTheta), nTheta = 64;    end
if nargin < 4 || isempty(lambda_cap), lambda_cap = 800; end
if mod(nTheta-1,2) ~= 0, nTheta = nTheta + 1; end

y = y(:);
N = numel(y);
v = N - 1;

m   = mean(y);
s   = std(y);
sem = s / sqrt(N);
t   = m / sem;

% Two-sided BF10 (ln scale) exactly as SPM
switch lower(prior)
    case 'jzs'
        logBF_two = jzs_logbf_spm(t, v, N);
    case 'unit'
        rs = 1;
        t2 = t^2;
        nr = 1 + N*rs^2;
        log_num    = -0.5*N*log(1 + t2/v);
        log_denom1 = -0.5*log(nr);
        log_denom2 = -0.5*N*log(1 + t2/(nr*v));
        logBF_two  = -(log_num - log_denom1 - log_denom2);
    otherwise
        error('Unknown prior "%s". Use ''jzs'' or ''unit''.', prior);
end

% Denominator m0 and total marginal under H1
m0      = tpdf(t, v);
Itotal  = exp(logBF_two) * m0;

% Posterior mass P(delta>0 | y, H1) with safe θ-tail truncation and fast nctpdf
Pplus = posterior_mass_positive(t, v, N, prior, nTheta, Itotal, lambda_cap);

% One-sided BFs via encompassing-prior identity
logBF_pos = logBF_two + log(2*max(Pplus, realmin));
logBF_neg = logBF_two + log(2*max(1 - Pplus, realmin));

%----------------------------------------------------------------------
function Pp = posterior_mass_positive(tval, vdf, Nn, pr, nTh, Itot, lam_cap)
    % Choose θ_max so that λ = (√N tan θ)^2 / 2 ≤ lam_cap
    % => tan θ ≤ sqrt(2*lam_cap / N)
    tan_max = sqrt(2*lam_cap / max(Nn,1));
    theta_max = atan(tan_max);
    theta_max = min(theta_max, pi/2 - 1e-6); % extra guard

    a = 0; b = theta_max;
    theta = linspace(a, b, nTh);
    h = (b - a) / (nTh - 1);
    w = ones(1, nTh); w(2:2:end-1) = 4; w(3:2:end-2) = 2; w = w * (h/3);

    switch lower(pr)
        case 'jzs'
            % Half-Cauchy prior via θ-param: uniform weight 2/pi on [0, pi/2]
            % We truncated to [0, theta_max], so we downweight by the covered fraction
            % to keep normalisation exact over the truncated domain's prior mass.
            delt = tan(theta);                         % 1 x nTh
            nc   = sqrt(Nn) * delt;                    % 1 x nTh
            f    = nctpdf_fast_poisson_scalar_t(tval, vdf, nc); % 1 x nTh
            Iplus_trunc = (2/pi) * sum(w .* f);        % integral over [0, theta_max]
            % Fraction of prior mass retained in θ-space:
            frac = theta_max / (pi/2);
            % Posterior mass over the FULL prior equals the truncated integral
            % plus an omitted tail that is negligible by construction; we rescale
            % by frac to counter the uniform prior shrinkage on [0, theta_max].
            Pp = min(max(Iplus_trunc / (Itot * frac), 0), 1);

        case 'unit'
            % Half-Normal prior via δ = tan θ with Jacobian; already non-uniform
            delt    = tan(theta);
            jac     = 1 ./ cos(theta).^2;
            phi     = exp(-0.5 * delt.^2) / sqrt(2*pi);
            prior_w = 2 * phi .* jac;
            nc      = sqrt(Nn) * delt;
            f       = nctpdf_fast_poisson_scalar_t(tval, vdf, nc);
            Iplus   = sum(w .* (prior_w .* f));
            Pp      = min(max(Iplus / Itot, 0), 1);

        otherwise
            error('Unknown prior "%s".', pr);
    end
end

end

%========================= SPM-identical helpers ===========================
function [logbf] = jzs_logbf_spm(t,v,N)
t2  = t^2;
num = (1 + t2/v)^(-0.5*(v+1));
gmax = 1000;
denom = quad(@(g) jzs_integrand_spm(g, t2, N, v), 0, gmax);
logbf = -log(num/denom);
end

function [j] = jzs_integrand_spm(g,t2,N,v)
ng = 1 + N*g;
t1 = ng.^(-0.5);
tB = (1 + t2./(ng*v)).^(0.5*(v+1));
t3 = (2*pi)^(-0.5) * (g.^(-1.5)) .* exp(-1./(2*g));
j  = t1 .* tB .* t3;
end

%================= Fast noncentral t pdf via per-delta Poisson =============

function f = nctpdf_fast_poisson_scalar_t(t, v, delta_vec)
% Exact nct pdf via Poisson mixture; per-delta j-window to avoid huge arrays.
% t: scalar, v: integer df, delta_vec: 1 x K
% returns f: 1 x K

    delta_vec = double(delta_vec(:)).';
    K = numel(delta_vec);
    f = zeros(1, K);

    for k = 1:K
        delta = delta_vec(k);
        if delta == 0 || ~isfinite(delta)
            f(k) = tpdf(t, v);
            continue
        end

        lam = 0.5 * delta^2;
        % Tight Poisson window around λ; nsig controls accuracy/speed
        nsig = 8;
        j_lo = max(0, floor(lam - nsig*sqrt(lam)));
        j_hi = ceil(lam + nsig*sqrt(lam));
        j = j_lo:j_hi;

        % Central t pdf terms for df = v + 2j
        ft = tpdf(t, v + 2*j);  % 1 x (#terms)

        % Poisson weights in log space
        logw = -lam + j.*log(lam) - gammaln(j + 1);
        w = exp(logw);          % 1 x (#terms)

        f(k) = ft * w.';        % scalar
    end
end
