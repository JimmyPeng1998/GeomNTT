clear
clc


run Run_me_first.m


temp=clock;
temp=temp(2)*30*24*3600+temp(3)*24*3600+temp(4)*3600+temp(5)*60+temp(6);
rng(round(temp))



%% Preparing for tensor completion
d = 3;
rr = 3;
r = [1, rr*ones(1,d-1), 1];
nn = 100;
n = nn*ones(1,d);

noise_level = [1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 0];

result = cell(length(noise_level), 1);


sizeOmega = 10*nn*d*rr^2;
sizeGamma = sizeOmega;

Omega = makeOmegaSet_mod(n, sizeOmega);
Gamma = makeOmegaSet_mod(n, sizeGamma);

A = TTeMPS_rand( r, n );
A = 1/norm(A) * A;
A = orthogonalize( A, A.order );


E = randn(prod(n),1);
E = E / norm(E);


X0 = TTeMPS_rand( r, n );
X0 = 1/norm(X0) * X0;
X0 = orthogonalize( X0, X0.order );

fprintf("__________________________________\n")
fprintf("Running code Exp1_LRTC_noisy.m\n\n")


for k = 1:length(noise_level)
    
    opts = struct('maxiter', 300, 'tol', 0, 'reltol',0, 'gradtol',0, 'minstepsize', eps, 'tolgradnorm', eps, ...
        'verbosity', 0);
    
    fprintf("Run with noise level %.0e: ", noise_level(k))
    
    full_dat = reshape(A(:)+ noise_level(k) * E(:), n);
    
    
    A_Omega = full_dat(sub2ind(n,Omega(:,1),Omega(:,2),Omega(:,3)));
    A_Gamma = full_dat(sub2ind(n,Gamma(:,1),Gamma(:,2),Gamma(:,3)));
    norm_A_Omega = norm( A_Omega );
    
    
    %% Manopt settings
    % The Euclidean gradient is treated as a sparse tensor
    problem.M = fixedTTrankfactory_sphere(n, r, true, 'real', Omega);
    
    % Tensor completion
    problem.cost = @(X) 0.5*norm( A_Omega - X(Omega) )^2;
    problem.egrad = @(X) X(Omega) - A_Omega;
    
    opts.statsfun = @(problem, x, stats, store) mystatsfun(problem, x, stats, store, Gamma, A_Gamma);
    
    % Methods
    [X,~,result{k},~] = conjugategradient(problem,X0,opts);
    
    
    relerr = norm(X(Gamma) - A_Gamma) / norm(A_Gamma);
    
    fprintf("relative error = %.4e\n", relerr)
end


%% Plot results
figure()

colors=get(gca,'ColorOrder');
fontSize=20;
lwidth=4;
msize=9;
color_solver=[[231 98 84]/255; [82 143 173]/255; [30 70 110]/255; ...
    [244 177 132]/255; colors(5,:); colors(2,:); colors(3,:); colors(6,:)];

linespec = {'-','-d','-s','-+','-x','-o'};

semilogy([result{6}.time], [result{6}.errorGamma],linespec{6},'LineWidth',lwidth,'MarkerSize',msize+6,'Color', color_solver(6,:))
hold on
for k = 5:-1:1
    semilogy([result{k}.time], [result{k}.errorGamma],linespec{k},'LineWidth',lwidth,'MarkerSize',msize+k,...
        'Color', color_solver(k,:))
    l = 0:0.01:20;
    plot(l,noise_level(k)*ones(length(l),1),'--','Color','#c0c0c0')
end
xlabel('Time (s)')
ylabel('Test error')
yticks(10.^(-14:2:0))
xlim([0 20])
ylim([1e-14, 1])

set(gca,'FontSize',fontSize)
set(gcf, 'renderer', 'painters')



