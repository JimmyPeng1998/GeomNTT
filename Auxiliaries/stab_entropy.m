function c = stab_entropy(vars, d, R)
% Entropy of R states
%
% c = stab_entropy(vars, d, R)
%
% Input:
%   vars: an element on the product manifold
%   d: number of qubits
%   R: number of components
%
% Output: 
%   c: entropy of R states
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 08, 2025.



%% Compute Renyi entropy
P = cell(4,1);
P{1} = speye(2);
P{2} = sparse([0 1; 1 0]);
P{3} = sparse([0 -1i; 1i 0]);
P{4} = sparse([1 0; 0 -1]);

c = zeros(R,1);

for j = 1:R
    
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
    
    
    
    
    c(j) = - log2(fourth_order/4^d) - d;
end
