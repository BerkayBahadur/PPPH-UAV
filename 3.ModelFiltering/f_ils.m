function [afix,sqnorm] = f_ils(ahat,Q,m)
% F_ILS  Integer least-squares (ILS) estimation of float ambiguities.
%
%   [afix,sqnorm] = f_ils(ahat,Q,m)
%
% ahat    float ambiguities (column, cycles)
% Q       their variance-covariance matrix (symmetric positive definite)
% m       number of integer candidates (default 2)
%
% afix    the m best integer candidates (n x m), best first
% sqnorm  their squared norms (ahat-afix)' Q^-1 (ahat-afix) (1 x m)
%
% The method is the least-squares ambiguity decorrelation adjustment:
% the covariance matrix is factored as Q = L' D L, decorrelated by an
% integer (unimodular) Z-transformation built from integer Gauss
% transformations and permutations, and the integer candidates are found by
% a depth-first search with a shrinking ellipsoid in the decorrelated space.
%
% References:
%   Teunissen PJG (1995) The least-squares ambiguity decorrelation
%     adjustment: a method for fast GPS integer ambiguity estimation.
%     J Geod 70:65-82
%   De Jonge P, Tiberius C (1996) The LAMBDA method for integer ambiguity
%     estimation: implementation aspects. LGR-Series 12, Delft University
%     of Technology
%   Chang XW, Yang X, Zhou T (2005) MLAMBDA: a modified LAMBDA method for
%     integer least-squares estimation. J Geod 79:552-565
%
% This file is part of PPPH-UAV (GNU General Public License v3).

if nargin < 3 || isempty(m), m = 2; end
ahat = ahat(:);
n = numel(ahat);
if size(Q,1) ~= n || size(Q,2) ~= n
    error('f_ils: Q must be %d x %d.', n, n);
end
Q = (Q + Q')/2;

% origin translation (numerics): search around a vector within (-1,1)
a0 = fix(ahat);
ah = ahat - a0;

[L,D] = ltdl(Q);
[L,D,Z] = reduction(L,D);
zh = Z'*ah;                                    % decorrelated float ambiguities
[zf,sqnorm] = search(L,D,zh,m);

afix = round(Z'\zf) + a0;                      % back-transformation
end

% ---------------------------------------------------------------------
function [L,D] = ltdl(Q)
% Q = L' * diag(D) * L, L unit lower triangular
n = size(Q,1);
L = zeros(n); D = zeros(n,1);
A = Q;
for i = n:-1:1
    D(i) = A(i,i);
    if D(i) <= 0, error('f_ils: Q is not positive definite.'); end
    L(i,1:i) = A(i,1:i)/sqrt(D(i));
    for j = 1:i-1
        A(j,1:j) = A(j,1:j) - L(i,1:j)*L(i,j);
    end
    L(i,1:i) = L(i,1:i)/L(i,i);
end
end

% ---------------------------------------------------------------------
function [L,D,Z] = reduction(L,D)
% decorrelation: integer Gauss transformations and symmetric permutations
% (LLL-type reduction); returns the transformed L, D and the unimodular Z
n = numel(D);
Z = eye(n);
j = n-1; k = n-1;
while j >= 1
    if j <= k
        for i = j+1:n                          % integer Gauss transformations
            mu = round(L(i,j));
            if mu ~= 0
                L(i:n,j) = L(i:n,j) - mu*L(i:n,i);
                Z(:,j)   = Z(:,j)   - mu*Z(:,i);
            end
        end
    end
    del = D(j) + L(j+1,j)^2*D(j+1);
    if del + 1e-6 < D(j+1)                     % permutation of j and j+1
        eta = D(j)/del;
        lam = D(j+1)*L(j+1,j)/del;
        D(j) = eta*D(j+1);
        D(j+1) = del;
        for q = 1:j-1
            a0 = L(j,q); a1 = L(j+1,q);
            L(j,q)   = -L(j+1,j)*a0 + a1;
            L(j+1,q) = eta*a0 + lam*a1;
        end
        L(j+1,j) = lam;
        L(j+2:n,[j j+1]) = L(j+2:n,[j+1 j]);
        Z(:,[j j+1]) = Z(:,[j+1 j]);
        k = j; j = n-1;
    else
        j = j-1;
    end
end
end

% ---------------------------------------------------------------------
function [zn,s] = search(L,D,zs,m)
% depth-first search of the m best integer vectors with a shrinking
% ellipsoid; conditional estimates from the last component to the first
n = numel(D);
S = zeros(n);
dist = zeros(n,1); zb = zeros(n,1); z = zeros(n,1); step = zeros(n,1);
zn = zeros(n,m); s = inf(1,m);
maxdist = inf; nn = 0; imax = 1;

k = n;
zb(k) = zs(k); z(k) = round(zb(k)); y = zb(k) - z(k); step(k) = 2*(y > 0) - 1;
while true
    newdist = dist(k) + y^2/D(k);
    if newdist < maxdist
        if k ~= 1                              % next (lower) level
            k = k - 1;
            dist(k) = newdist;
            S(k,1:k) = S(k+1,1:k) + (z(k+1) - zb(k+1))*L(k+1,1:k);
            zb(k) = zs(k) + S(k,k);
            z(k) = round(zb(k)); y = zb(k) - z(k); step(k) = 2*(y > 0) - 1;
        else                                   % a candidate
            if nn < m
                nn = nn + 1;
                if nn == 1 || newdist > s(imax), imax = nn; end
                zn(:,nn) = z; s(nn) = newdist;
                if nn == m, [maxdist,imax] = max(s); end
            elseif newdist < s(imax)
                zn(:,imax) = z; s(imax) = newdist;
                [maxdist,imax] = max(s);
            end
            z(1) = z(1) + step(1); y = zb(1) - z(1);
            step(1) = -step(1) - (2*(step(1) > 0) - 1);
        end
    else
        if k == n, break, end                  % search finished
        k = k + 1;
        z(k) = z(k) + step(k); y = zb(k) - z(k);
        step(k) = -step(k) - (2*(step(k) > 0) - 1);
    end
end
[s,o] = sort(s(1:nn)); zn = zn(:,o);
end
