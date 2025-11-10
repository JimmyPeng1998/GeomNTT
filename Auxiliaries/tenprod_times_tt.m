function Y = tenprod_times_tt(A,X)
% Compute the product (A{d}\otimes A{d-1}\otimes ... \otimes A{1})X(:), where
% A{k} is a n(k)-by-n(k) matrix, X is a TT/MPS tensor
% 
% function Y = tenprod_times_tt(A,X)
% 
% Inputs:
%   A{k}: a n(k)-by-n(k) matrix
%   X: a TTeMPS tensor
%
% Outputs:
%   Y: the result of product (A{d}\otimes A{d-1}\otimes ... \otimes
%   A{1})X(:), which is a TTeMPS tensor
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 03, 2025.

n = X.size;
d = X.order;
r = X.rank;

U = cell(1,d);

for k = 1:d
    % Compute 2-mode product Uk x2 A{k}
%     Uk2 = reshape(permute(X.U{k},[2,1,3]),n(k),r(k)*r(k+1));
%     YUk2 = A{k} * Uk2;
%     U{k} = permute(reshape(YUk2, [n(k),r(k),r(k+1)]),[2 1 3]);
    U{k} = tensorprod_ttemps(X.U{k},A{k},2);
end

Y = TTeMPS(U);