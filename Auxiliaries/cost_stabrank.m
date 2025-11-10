function c = cost_stabrank(vars, phi, d, R, lambda, U)
% cost function of the approximate stablizer rank
%
% c = cost_stabrank(vars, phi, d, R, lambda, U)
%
% Input:
%   vars: an element on the product manifold
%   phi: target state
%   d: number of qubits
%   R: number of components
%   lambda: penalty parameter (lambda = 1)
%   U: pre-computed component
%
% Output: 
%   c: the cost function of the approximate stablizer rank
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

c = 0.5 * norm(temp)^2;


%% Compute Renyi entrophy
for j = 1:R
    
    C = cell(1,d);
    for k = 1:d
        temp = vars.psi{j}.U{k}(:);
        
        temp_conj = temp;

        sz = size(vars.psi{j}.U{k});
        
        if length(sz) == 2
            sz = [sz 1];
        end
        
        temp = reshape(kron(kron(kron(temp, temp_conj), temp), temp_conj), kron([1 1 1 1],sz));
        temp = permute(temp, [1 4 7 10 2 5 8 11 3 6 9 12]);
        temp = reshape(temp, [sz(1)^4 2^4 sz(3)^4]);
        C{k} = tensorprod_ttemps(temp, U.', 2);
    end
    
    Y = TTeMPS(C);
    c = c + lambda * ( - log2(norm(Y)^2) - d);
    
end



