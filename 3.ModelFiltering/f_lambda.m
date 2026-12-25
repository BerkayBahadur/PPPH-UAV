function [afx,sq,acc] = f_lambda(a,Q,thrR)
% F_LAMBDA  Integer least-squares estimation of float ambiguities with the
% LAMBDA method (f_ils) and validation by the ratio test.
%
%   [afx,sq,acc] = f_lambda(a,Q,thrR)
%
% a, Q   float ambiguities (cycles, column) and their covariance matrix
% thrR   ratio-test threshold: the best candidate is accepted if the squared
%        norm of the second best is at least thrR times that of the best
%
% afx    best and second-best integer candidates (n x 2)
% sq     their squared norms (1 x 2)
% acc    true if the best candidate is accepted

acc = false;
[afx,sq] = f_ils(a,Q,2);
if size(afx,2) < 2 || sq(1) <= 0, return, end
acc = sq(2)/sq(1) >= thrR;
end
