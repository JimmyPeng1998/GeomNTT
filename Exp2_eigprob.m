clear
clc




run Run_me_first.m


temp=clock;
temp=temp(2)*30*24*3600+temp(3)*24*3600+temp(4)*3600+temp(5)*60+temp(6);
rng(round(temp))

d_list = 32;
rr_list = 4;


dists = zeros(length(d_list), length(rr_list));
infos = cell(length(d_list), length(rr_list));
costs = zeros(length(d_list), length(rr_list));
stores = zeros(length(d_list), length(rr_list));


info_tots = cell(length(d_list),1);

%% Preparing for tensor optimization
for j = 1:length(d_list)
    d = d_list(j);
    nn = 2;
    n = nn*ones(1,d);
    
    
    %% Eigen pairs by eigs with small d
    if d <= 16
        Sx = sparse([0 1; 1 0]);
        Sz = sparse([1 0; 0 -1]);
        for k = 1:d
            if k == 1
                A = - kron( kron(speye(prod(n(1:k-1))), Sx), speye(prod(n(k+1:d))));
            else
                A = A - kron( kron(speye(prod(n(1:k-1))), Sx), speye(prod(n(k+1:d))));
            end
        end
        for k = 1:d-1
            A = A - kron( kron(kron(speye(prod(n(1:k-1))), Sz), Sz), speye(prod(n(k+2:d))));
        end
        
        tic
        [U,V] = eigs(A,1,'smallestreal');
        toc
        
        abs(V + 2 * sum((sin(pi*(2*(1:d)-1)/(4*d+2)))))
    end
    
        
        opts = struct('maxiter', 200, 'tol', 0, 'reltol',0, 'gradtol',0, 'minstepsize', eps, 'tolgradnorm', 1e-8,...
            'verbosity',0);
        
        r = ones(1,d+1);
        
        
        %% Manopt settings
        problem.M = fixedTTrankfactory_sphere(n, r, true, 'real');
        problem.cost = @(X) 0.5*costfun_Ising(X);
        problem.egrad = @(X) egrad_Ising(X);
        
        
        X0 = TTeMPS_rand( r, n );
        X0 = 1/norm(X0) * X0;
        X0 = orthogonalize( X0, X0.order );
        
        
        fprintf("____________________________________________________________________\n")
        fprintf("--------------------------------------------------------------------\n")
        fprintf("Test with rank increasing\n")
        opts.solver = 'RCG';
        opts.maxrank = min([1, max(rr_list)*ones(1,d-1), 1], 2.^[0:(d/2) (d/2-1):-1:0]);
        opts.verbosity = 0;
        opts.maxiter = 20;
        opts.lastiter = 20;
        [X, info_tots{j}] = normTT_rankincrease_mod(problem, X0, opts);
        
    
    
    fprintf("\n\n\n")
end


%% Plotting result
for j = 1:length(d_list)
    
    d = d_list(j);
    nn = 2;
    n = nn*ones(1,d);
    
    V = - 2 * sum((sin(pi*(2*(1:d)-1)/(4*d+2))));
    
        inds = find([info_tots{j}.iter]==0);
        inds = [inds(2:end)-1 length([info_tots{j}.iter])];
        
        temp_time = [info_tots{j}.time];
        seq_duration = cumsum(temp_time);
        
        temp_cost = [info_tots{j}.cost];
        seq_cost = abs(2*temp_cost - V) / abs(V);
end



figure()
lwidth=3;
msize=10;
fontSize=20;
semilogy(seq_duration,seq_cost,'LineWidth',lwidth)
hold on
for k = 1:length(inds)-1
    plot(seq_duration(inds(k))*ones(1001,1),linspace(1e-6,1,1001),'--','LineWidth',1,'Color','#c0c0c0')
    text(seq_duration(inds(k))-2,2*seq_cost(inds(k)),'Rank increase','Color','#c0c0c0', 'fontsize', fontSize)
end
xlabel('Time (s)')
ylabel('Rel. error on $\lambda_{\min}$', 'Interpreter', 'latex')
set(gca, 'fontsize', fontSize)
set(gcf, 'renderer', 'painters')

