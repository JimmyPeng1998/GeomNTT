function c = costfun_Laplace(X)
% Compute the inner product \langle X, A(X) \rangle, where A is the
% discretization of d-dimensional Laplace operator
% 
% function c = costfun_Laplace(X)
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




c = innerprod(X, egrad_Laplace(X));
