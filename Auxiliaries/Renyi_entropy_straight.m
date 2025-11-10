function c = Renyi_entropy_straight(phi, P)
% Computing Renyi-2 entropy in a straightforward manner
%
% c = Renyi_entropy_straight(phi, P)
%
% Input:
%   phi: target state
%   P: Pauli string
%
% Output: 
%   c: the Renyi-2 entropy in a straightforward manner
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 23, 2025.



d = phi.order;

inds = ones(d,1);

full_mat = 0;

K = length(P);

for t = 1:K^d
    
    P_string = cell(d,1);
    for k = 1:d
        P_string{k} = P{inds(k)};
    end
    
    P_psi = tenprod_times_tt(P_string, phi);
    
    P_psi = P_psi(:);
    
    full_mat = full_mat + P_psi * P_psi';
    
    
    inds(1) = inds(1) + 1;
    for k = 1:d
        if inds(k) <= K || t == K^d
            break
        end
        
        % inds(k) = 5
        inds(k) = 1;
        inds(k+1) = inds(k+1) + 1;
    end
    
end


c = -log(norm(full_mat,'fro')^2);