function value = gaussian_logpdf(x, mu, P)
% GAUSSIAN_LOGPDF Numerically stable multivariate Gaussian log density.
    x = x(:); mu = mu(:);
    P = 0.5*(P+P.');
    [L,p] = chol(P,'lower');
    if p ~= 0
        P = P+1e-10*eye(numel(x));
        [L,p] = chol(P,'lower');
        if p ~= 0
            value = -Inf;
            return;
        end
    end
    z = L\(x-mu);
    value = -0.5*(numel(x)*log(2*pi)+2*sum(log(diag(L)))+z.'*z);
end
