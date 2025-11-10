function c = stab_residual(vars, phi, R)
% Infidelity of the target state
%
% c = stab_residual(vars, phi, R)
%
% Input:
%   vars: an element on the product manifold
%   phi: target state
%   R: number of components
%
% Output: 
%   c: infidelity of the target state
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 08, 2025.



%% Compute residual
temp = phi;
for j = 1:R
    temp = temp - vars.c(j) * vars.psi{j};
end

c = norm(temp);

