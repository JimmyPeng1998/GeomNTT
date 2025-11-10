function Y = egrad_Laplace(X)
% Compute the product A(X), where A is the
% discretization of d-dimensional Laplace operator
%
% function Y = egrad_Laplace(X)
%
% Input:
%   X: a TTeMPS tensor
%
% Output:
%   Y: the result of the inner product \langle X, A(X) \rangle

% n = X.size;
% d = X.order;
% 
% for k = 1:d
%     Yk = X;
% 
%     onevec = ones(n(k),1);
%     A = spdiags([-onevec 2*onevec -onevec],[-1 0 1], n(k), n(k));
%     Yk.U{k} = tensorprod_ttemps(Yk.U{k}, A, 2);
% 
%     if k == 1
%         Y = Yk;
%     else
%         Y = Y + Yk;
%     end
% end


n = X.size;
d = X.order;
Yk = cell(d,1);
for k = 1:d
    
    onevec = ones(n(k),1);
    A = spdiags([-onevec 2*onevec -onevec],[-1 0 1], n(k), n(k));
    Yk{k} = tensorprod_ttemps(X.U{k}, A, 2);
end

C = cell(1,d);
C{1} = cat(3,  Yk{1}, X.U{1});

for k = 2:d-1
    sz = size(X.U{k});
    zeroblock = zeros(sz);
    tmp1 = cat(3, X.U{k}, zeroblock);
    tmp2 = cat(3, Yk{k}, X.U{k});
    C{k} = cat(1, tmp1, tmp2);
end

C{d} = cat(1, X.U{d}, X.U{d} + Yk{d});
Y = TTeMPS(C) - X;



