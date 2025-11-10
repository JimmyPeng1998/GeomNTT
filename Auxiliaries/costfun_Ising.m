function c = costfun_Ising(X)
% Compute the inner product \langle X, A(X) \rangle, where A is the
% transverse field Ising Hamitonian
% 
% function c = costfun_Ising(X)
% 
% Input:
%   X: a TTeMPS tensor
%
% Output:
%   c: the result of the inner product \langle X, A(X) \rangle
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 05, 2025.



%% Compute in a straightforward manner
% d = X.order;
% c = 0;
% 
% Sx = sparse([0 1; 1 0]);
% Sz = sparse([1 0; 0 -1]);
% 
% 
% 
% %% Sz part
% for k = 1:d-1
%     Y = X;
%     Y.U{k} = tensorprod_ttemps(Y.U{k}, Sz, 2);
%     Y.U{k+1} = tensorprod_ttemps(Y.U{k+1}, Sz, 2);
%     c = c + innerprod(X, Y);
% end
% 
% %% Sx part
% for k = 1:d
%     Y = X;
%     Y.U{k} = tensorprod_ttemps(Y.U{k}, Sx, 2);
%     c = c + innerprod(X, Y);
% end
% 
% c = -c;

%% Compute by inner product
c = innerprod(X, egrad_Ising(X));
