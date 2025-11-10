function stats = mystatsfun(problem, x, stats, store, Gamma, A_Gamma)
% Computing the test error in low-rank tensor completion
%
% stats = mystatsfun(problem, x, stats, store, Gamma, A_Gamma)
%
% Input:
%   problem: required by Manopt
%   x: a TTeMPS tensor
%   stats: required by Manopt
%   store: required by Manopt
%   Gamma: a validation set
%   A_Gamma: observed entries of A on Gamma
%
% Output: 
%   stats.errorGamma: Test error on Gamma
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Aug. 30, 2025.
    stats.errorGamma = norm(x(Gamma) - A_Gamma) / norm(A_Gamma);
end
