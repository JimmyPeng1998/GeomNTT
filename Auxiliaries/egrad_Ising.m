function Y = egrad_Ising(X)
% Compute the product A(X), where A is the
% transverse field Ising Hamitonian
% 
% function Y = egrad_Ising(X)
% 
% Input:
%   X: a TTeMPS tensor
%
% Output:
%   Y: the result of the product A(X)
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 08, 2025.



%% Compute in a straightforward manner
% d = X.order;
% 
% Sx = sparse([0 1; 1 0]);
% Sz = sparse([1 0; 0 -1]);
% 
% 
% %% Sz part
% for k = 1:d-1
%     Yk = X;
%     Yk.U{k} = tensorprod_ttemps(Yk.U{k}, Sz, 2);
%     Yk.U{k+1} = tensorprod_ttemps(Yk.U{k+1}, Sz, 2);
%     if k == 1
%         Y = - Yk;
%     else
%         Y = Y - Yk;
%     end
% end
% 
% %% Sx part
% for k = 1:d
%     Yk = X;
%     Yk.U{k} = tensorprod_ttemps(Yk.U{k}, Sx, 2);
%     Y = Y - Yk;
% end





Sx = sparse([0 1; 1 0]);
Sz = sparse([1 0; 0 -1]);

d = X.order;
breveU = cell(d,1);


%% Sz part
for k = 1:d
    breveU{k} = tensorprod_ttemps(X.U{k}, Sz, 2);
end

tildeU = cell(d,1);
%% Sx part
for k = 1:d
    tildeU{k} = tensorprod_ttemps(X.U{k}, Sx, 2);
end



%% Construct the gradient
C = cell(1,d);
C{1} = cat(3, tildeU{1}, cat(3,  breveU{1}, X.U{1}));

for k = 2:d-1
    sz = size(X.U{k});
    zeroblock = zeros(sz);
    temp1 = cat(3, cat(3, X.U{k}, zeroblock), zeroblock);
    temp2 = cat(3, cat(3, breveU{k}, zeroblock), zeroblock);
    temp3 = cat(3, tildeU{k}, cat(3,  breveU{k}, X.U{k}));
    C{k} = cat(1, cat(1, temp1, temp2), temp3);
end

C{d} = cat(1, cat(1, X.U{d}, breveU{d}), tildeU{d});

Y = -TTeMPS(C);




