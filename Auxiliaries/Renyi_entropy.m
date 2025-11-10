function c = Renyi_entropy(phi, U)
% Computing the Renyi-2 entropy of a state
%
% c = Renyi_entropy(phi, U)
%
% Input:
%   phi: target state, a TTeMPS tensor
%   U: pre-computed component
%
% Output: 
%   c: the Renyi-2 entropy of a state
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 23, 2025.





%% Compute 2 Renyi entropy
d = phi.order;
C = cell(1,d);
for k = 1:d
    temp = phi.U{k}(:);
    temp_conj = (temp);
    
    sz = size(phi.U{k});
    
    if length(sz) == 2
        sz = [sz 1];
    end
    
%     temp = reshape(kron(kron(kron(temp, temp_conj), temp), temp_conj), kron([1 1 1 1],sz));
%     temp = permute(temp, [1 4 7 10 2 5 8 11 3 6 9 12]);
%     temp = reshape(temp, [sz(1)^4 2^4 sz(3)^4]);
%     C{k} = tensorprod_ttemps(temp, U.', 2);
    
    
    temp = reshape(kron(temp, temp_conj), kron([1 1],sz));
    temp = permute(temp, [1 4 2 5 3 6]);
    temp = reshape(temp, [sz(1)^2 sz(2)^2 sz(3)^2]);
    C{k} = tensorprod_ttemps(temp, U.', 2);
end

Y = TTeMPS(C);
c = -log(norm(Y)^2);
