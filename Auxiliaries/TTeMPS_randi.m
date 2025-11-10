function x = TTeMPS_randi(r, n)
% TTeMPS_randi Create random TTeMPS tensor with complex numbers
%   X = TTEMPS_RAND(R, N) creates a length(N)-dimensional TTeMPS tensor
%   of size N(1)*N(2)*...N(end) with ranks R by filling the cores with
%   complex numbers.
%   Note that the first and last entry of the rank vector must be 1.
%
%   TTeMPS Toolbox. 
%   Michael Steinlechner, 2013-2016
%   Questions and contact: michael.steinlechner@epfl.ch
%   BSD 2-clause license, see LICENSE.txt
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Change log: 
%   - Renfeng Peng, Apr. 16, 2025.
    
    if length(r) ~= length(n)+1
        error('Size mismatch in arguments')
    end

    U = cell(1, length(n));
    for i = 1:length(n)
        U{i} = rand(r(i), n(i), r(i+1)) + 1i*rand(r(i), n(i), r(i+1));
    end
    x = TTeMPS(U);
end
