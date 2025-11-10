function vars_dot = egrad_stabrank(vars, phi, d, R, lambda)
% Euclidean gradient of the cost function of approximate stablizer rank
% NOT used in practice. Only for checking the cost function and gradient.
%
% vars_dot = egrad_stabrank(vars, phi, d, R, lambda)
%
% Input:
%   vars: an element on the product manifold
%   phi: target state
%   d: number of qubits
%   R: number of components
%   lambda: penalty parameter (lambda = 1)
%
% Output: 
%   vars_dot: the Euclidean gradient of the cost function of approximate
%   stablizer rank 
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 08, 2025.




%% Compute derivative to c
res = -phi;
vars_dot.c = zeros(R,1);
for j = 1:R
    res = res + vars.c(j) * vars.psi{j};
end

for j = 1:R
    vars_dot.c(j) = innerprod(vars.psi{j}, res);
end




%% Compute derivative to |psi_j>
vars_dot.psi = cell(R,1);
P = cell(4,1);
P{1} = speye(2);
P{2} = sparse([0 1; 1 0]);
P{3} = sparse([0 -1i; 1i 0]);
P{4} = sparse([1 0; 0 -1]);






for j = 1:R
    % Residual
    vars_dot.psi{j} = conj(vars.c(j)) * res;
    
    
    % Renyi entrophy
    % The current realization is straightforward
    inds = ones(d,1);
    
    fourth_order = 0;
    
    for t = 1:4^d
        P_string = cell(d,1);
        for k = 1:d
            P_string{k} = P{inds(k)};
        end
        
        P_psi = tenprod_times_tt(P_string, vars.psi{j});
        
        ip = real(innerprod(vars.psi{j}, P_psi));
        
        fourth_order = fourth_order + ip^4;
        
        if t == 1
            temp = ip^3 * P_psi;
        else
            temp = temp + ip^3 * P_psi;
        end
        
        inds(1) = inds(1) + 1;
        for k = 1:d
            if inds(k) <= 4 || t == 4^d
                break
            end
            
            % inds(k) = 5
            inds(k) = 1;
            inds(k+1) = inds(k+1) + 1;
        end
        
    end
    
    vars_dot.psi{j} = vars_dot.psi{j} - (8 * lambda / (log(2) * fourth_order)) * temp;
    
end

