function [X, info_tot] = normTT_rankincrease_mod(problem, X0, opts)
% Rank-increasing procedure for optimization on NTT tensors, where the rank
% parameter increase simultaneously along all modes
%
% [X, info_tot] = normTT_rankincrease_mod(problem, X0, opts)
%
% Input:
%   problem: required by Manopt
%   X0: initial guess in NTT format
%   opts:
%       - maxrank: maximal rank parameter ([1,3,3,...,1])
%       - maxiter: maximal iteration at each fixed-rank search (10)
%       - epsilon: increasing the rank with norm-epsilon columns (1e-8)
%       - solver: the selected solver (RGD)
%       - field: real or complex numbers (comp)
%
% Output: 
%   X: resulting tensor
%   info_tot: summary of info in each inner iteration
%
% Reference: Normalized tensor train decomposition,
%    Renfeng Peng, Chengkai Zhu, Bin Gao, Xin Wang, and Ya-xiang Yuan,
%    https://arxiv.org/abs/2511.04369
%
% Original author: Renfeng Peng, Sept. 04, 2025.

d = X0.order;
n = X0.size;
r = X0.rank;

%% Default settings for opts
% The maximal rank allowed
if ~isfield( opts, 'maxrank');      opts.maxrank = [1 3*ones(1,d-1) 1]  ;         end
% The maximal iteration at each fixed-rank search
if ~isfield( opts, 'maxiter');      opts.maxiter = 10;          end
% Increasing the rank with norm-epsilon columns
if ~isfield( opts, 'epsilon');      opts.epsilon = 1e-8;        end
% The selected solver
if ~isfield( opts, 'solver');       opts.solver = 'RGD';          end
% The field
if ~isfield( opts, 'field');        opts.field = 'comp';          end
% Solver
switch opts.solver
    case 'RGD'
        solver = @(problem,X0,opts) steepestdescent(problem,X0,opts);
    case 'RBB'
        solver = @(problem,X0,opts) barzilaiborwein(problem,X0,opts);
    case 'RCG'
        solver = @(problem,X0,opts) conjugategradient(problem,X0,opts);
    case 'RTR'
        solver = @(problem,X0,opts) trustregions(problem,X0,opts);
end







%% Begin optimization

if isfield( opts, 'Omega')
    problem.M = fixedTTrankfactory_sphere(n, r, true, opts.field, opts.Omega);
else
    problem.M = fixedTTrankfactory_sphere(n, r, true, opts.field);
end
disp('____________________________________________________________________');
disp(['Optimization with rank r = ' num2str(max(X0.rank)) ' ...']);

[X, ~, info_tot, ~] = solver(problem,X0,opts);
r = X.rank;
s = [info_tot.cost];
V = - 2 * sum((sin(pi*(2*(1:d)-1)/(4*d+2))));
fprintf("Relative error on lambda: %.2e\n", abs(2*s(end) - V)/abs(V));


while max(X.rank ~= opts.maxrank)
    disp('____________________________________________________________________');
    for i = 2:d
        % Rank increase
        if r(i) == opts.maxrank(i)
            continue
        end
        %         disp(['Increase rank r(' num2str(i) ') from ' num2str(r(i)) ' to ' num2str(r(i)+1) ':']);
        Xnew = increaseRank(X, 1, i, opts.epsilon);
        Xnew = orthogonalize(Xnew, d);
        r = Xnew.rank;
        X = Xnew;
    end
    disp(['Optimization with rank r = ' num2str(max(X.rank)) ' ...']);
    
    
    % Optimization with new rank
    if isfield( opts, 'Omega')
        problem.M = fixedTTrankfactory_sphere(n, r, true, opts.field, opts.Omega);
    else
        problem.M = fixedTTrankfactory_sphere(n, r, true, opts.field);
    end
    
    
    if max(X.rank ~= opts.maxrank) == 0
        opts.maxiter = opts.lastiter;
    end
    [X, ~, info, ~] = solver(problem, Xnew, opts);
    
    % Concatenate results
    info_tot = [info_tot info];
    s = [info_tot.cost];
    V = - 2 * sum((sin(pi*(2*(1:d)-1)/(4*d+2))));
    fprintf("Relative error on lambda: %.2e\n", abs(2*s(end) - V)/abs(V));
end



end


function X = increaseRank( X, inc, idx, epsilon )

r = X.rank;
n = X.size;
d = X.order;

if ~exist('epsilon','var')
    epsilon = 1e-8;
end

X.U{idx-1} = cat( 3, X.U{idx-1}, epsilon*randn(r(idx-1), n(idx-1), inc) );
X.U{idx} = cat( 1, X.U{idx}, epsilon*randn(inc, n(idx), r(idx+1)) );
end

