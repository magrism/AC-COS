% REPLICATE_ALPHABET  Empirical application of COS and AC-COS.
% Open this script and press Run. MATLAB R2025a or later is sufficient;
% no additional toolboxes or internet connection are needed.
% The 36 observed quotes are included in alphabet_quotes.csv.
% Tables remain in the workspace and are printed; figures open on screen.
% No figures, result files, logs or intermediate files are saved.
%
% Data: Yang and Hospedales (2023), Mixture of Normalizing Flows for European
% Option Pricing, UAI, PMLR 216, 2390--2399; github.com/qmfin/option_data.
% Sample: Alphabet calls, 3 February 2020, 11 days to maturity.
% Source revision: 90836a80010f582a34d8f0290539f0bb2167dd59.
% The source repository does not specify a data redistribution licence.

clearvars;
folder = fileparts(mfilename('fullpath'));
if isempty(folder), folder = pwd; end
addpath(folder);
tolerances = [1e-4 1e-6];
termCounts = 2.^(4:16);
halfWidths = [2 2.5 3];
maxN = 65536;
showFigures = true;                  % False for a noninteractive calculation.
outputNames = ["Price","Delta","Gamma","Vega"];
methodNames = ["COS","AC-COS leading","AC-COS two-term"];

%% Read the observed quotes
quotes = readtable(fullfile(folder,'alphabet_quotes.csv'));
K = quotes.strike_price.';
marketPrices = quotes.option_price.';
T = quotes.tau(1); r = quotes.risk_free_rate(1);
F = quotes.forward_price(1); discount = exp(-r*T);
S = F*discount;
fprintf('\nAlphabet, 3 February 2020: %d calls, 11 days to maturity.\n',numel(K));

%% Recalibrate using direct integration, independently of COS
fprintf('Calibrating symmetric VG from the observed quotes...\n');
[fit,calibrationStarts] = calibrate(F,K,T,discount,marketPrices);
bsVolatility = fminbnd(@(vol)mean((blackCall(F,K,T,discount,vol)-marketPrices).^2), ...
    0.01,1,optimset('TolX',1e-12,'Display','off'));
fittedPrices = mixturePrice(F,K,T,fit(1),fit(2),discount,2e-13);
bsPrices = blackCall(F,K,T,discount,bsVolatility);
calibration = table(fit(1),fit(2),T/fit(2),sqrt(mean((fittedPrices-marketPrices).^2)), ...
    bsVolatility,sqrt(mean((bsPrices-marketPrices).^2)), ...
    'VariableNames',{'Sigma','Nu','q','VG_RMSE','BS_Volatility','BS_RMSE'});
disp(calibration);

% Freeze the published calibration for the numerical comparisons. Repeating
% optimization can slightly change the last digits and integer crossings.
% These constants are model parameters, not stored data or reference prices.
model = struct('S',S,'r',r,'T',T,'sigma',0.525153823536246,'nu',0.0249684139167321);
assert(max(abs(fit-[model.sigma model.nu]))<5e-5, ...
    'Recalibration differs materially from the published fit.');
lambda = model.sigma^2*model.nu/2;
q = T/model.nu;
location = (r+log1p(-lambda)/model.nu)*T;
interval = location+[-2 2];
fprintf('Numerical comparisons use fixed sigma=%.15g, nu=%.15g, q=%.9f.\n', ...
    model.sigma,model.nu,q);

%% Independent reference prices and Greeks by direct numerical integration
reference = mixtureReference(model,K,2.5e-14);
coarserReference = mixtureReference(model,K,5e-14);
esscherPrices = mixturePrice(F,K,T,model.sigma,model.nu,discount,2e-13);
besselGamma = discount*K/S^2 .* vgDensity(model,log(K/S));
referenceChecks = table(outputNames.',max(abs(reference-coarserReference),[],2), ...
    'VariableNames',{'Output','QuadratureRefinement'});
disp(referenceChecks);
assert(max(abs(reference(1,:)-esscherPrices))<1e-8);
assert(max(abs(reference(3,:)-besselGamma))<1e-10);
% Check Vega independently by a five-point difference of integrated prices.
h = 3e-4*model.sigma;
shifted = zeros(4,numel(K));
shifts = [-2 -1 1 2];
for j = 1:4
    shifted(j,:) = mixturePrice(F,K,T,model.sigma+shifts(j)*h,model.nu,discount,2e-13);
end
vegaDifference = max(abs([1 -8 8 -1]*shifted/(12*h)-reference(4,:)));
assert(vegaDifference<1e-7,'Independent Vega check failed.');
fprintf('Independent checks: price %.3g, Gamma %.3g, Vega %.3g.\n', ...
    max(abs(reference(1,:)-esscherPrices)),max(abs(reference(3,:)-besselGamma)),vegaDifference);

%% Convergence at powers of two: table and figure in the main text
errors = zeros(numel(termCounts),4,3);
for j = 1:numel(termCounts)
    N = termCounts(j);
    base = CosMethods.COS(model,K,N,interval);
    [leading,second] = CosMethods.correction(model,K,N,interval);
    errors(j,:,1) = max(abs(base-reference),[],2).';
    errors(j,:,2) = max(abs(base+leading-reference),[],2).';
    errors(j,:,3) = max(abs(base+leading+second-reference),[],2).';
end
gridCounts = table;
for tolerance = tolerances
    for g = 1:4
        counts = NaN(1,3);
        for method = 1:3
            suffix = flip(cummax(flip(errors(:,g,method))));
            hit = find(suffix<=tolerance,1);
            if ~isempty(hit), counts(method) = termCounts(hit); end
        end
        gridCounts = [gridCounts; table(tolerance,outputNames(g),counts(1),counts(2),counts(3), ...
            'VariableNames',{'Tolerance','Output','COS','Leading','TwoTerm'})]; %#ok<AGROW>
    end
end
fprintf('\nSmallest powers of two passing at all subsequent tested counts:\n');
disp(gridCounts);

%% Every integer count, including the interval-widening check
% A count is reported only when it and all larger TESTED integers pass.
% This is an empirical check through maxN, not a guarantee beyond maxN.
integerCounts = table;
priceIntegerCounts = table;
for width = halfWidths
    fprintf('Checking every N=2:%d at half-width %.1f...\n',maxN,width);
    ab = location+[-width width];
    integerErrors = CosMethods.integerErrors(model,K,ab,reference,maxN);
    for g = 1:4
        for method = 1:3
            e = integerErrors(:,g,method);
            [first,stable] = passingCounts(e,1e-6);
            verifyCrossing(model,K,ab,reference,g,method,stable,1e-6);
            integerCounts = [integerCounts; table(width,outputNames(g),methodNames(method), ...
                first,stable,maxN,'VariableNames', ...
                {'HalfWidth','Output','Method','FirstPassing','AllLargerTestedPass','LargestTestedN'})]; %#ok<AGROW>
        end
    end
    if width == 2
        for tolerance = tolerances
            for method = 1:2
                e = integerErrors(:,1,method);
                [first,stable] = passingCounts(e,tolerance);
                verifyCrossing(model,K,ab,reference,1,method,stable,tolerance);
                priceIntegerCounts = [priceIntegerCounts;table(tolerance,methodNames(method),first,stable, ...
                    'VariableNames',{'Tolerance','Method','FirstPassing','AllLargerTestedPass'})]; %#ok<AGROW>
            end
        end
    end
end
clear integerErrors;
fprintf('\nInterval-widening table (absolute tolerance 1e-6):\n');
disp(integerCounts);

%% Price counts selected from the bounds, without using reference prices
z = 16;
assert(lambda*z^2<1,'Chosen exponential moment does not exist.');
rawEta = discount*(3*S*exp(interval(2))-2*min(K))*exp(-2*z)*(1-lambda*z^2)^(-q);
eta = 1e-8;
assert(rawEta<eta,'The adopted interval-error allowance is too small.');
boundCounts = table;
for tolerance = tolerances
    for method = 1:2
        budget = tolerance-eta;
        lo = 1; hi = 2;
        while maximumBound(model,K,hi,interval,method)>budget, hi = 2*hi; end
        while hi-lo>1
            mid = floor((lo+hi)/2);
            if maximumBound(model,K,mid,interval,method)<=budget
                hi = mid;
            else
                lo = mid;
            end
        end
        N = hi;
        value = evaluate(model,K,N,interval,method);
        observed = max(abs(value(1,:)-reference(1,:)));
        totalBound = eta+maximumBound(model,K,N,interval,method);
        assert(totalBound<=tolerance && observed<=tolerance);
        empirical = priceIntegerCounts.AllLargerTestedPass( ...
            priceIntegerCounts.Tolerance==tolerance & priceIntegerCounts.Method==methodNames(method));
        boundCounts = [boundCounts;table(tolerance,methodNames(method),N,empirical,totalBound,observed, ...
            'VariableNames',{'Tolerance','Method','BoundSelectedN','AllLargerTestedPass','TotalBound','ObservedError'})]; %#ok<AGROW>
    end
end
fprintf('\nInterval bound %.9g; adopted eta %.1g. Price-bound table:\n',rawEta,eta);
disp(boundCounts);

%% Warmed-up timing at matched accuracy for all 36 strikes and four outputs
% Results depend on hardware; all coefficient and tail work is included.
timings = table;
for tolerance = tolerances
    rows = gridCounts(gridCounts.Tolerance==tolerance,:);
    for method = 1:3
        columns = {'COS','Leading','TwoTerm'};
        N = max(rows.(columns{method}));
        assert(isfinite(N),'No tested count meets the requested tolerance.');
        call = @() evaluate(model,K,N,interval,method);
        for warmup = 1:3, call(); end
        timer = tic; call(); pilot = toc(timer);
        repeats = max(1,min(100,ceil(0.06/max(pilot,1e-6))));
        batches = zeros(7,1);
        for batch = 1:7
            timer = tic;
            for repeat = 1:repeats, call(); end
            batches(batch) = toc(timer)/repeats;
        end
        timings = [timings;table(tolerance,methodNames(method),N,1000*median(batches), ...
            'VariableNames',{'Tolerance','Method','N','Milliseconds'})]; %#ok<AGROW>
    end
end
disp(timings);

%% Display the market fit and convergence figures
if showFigures
    marketIV = impliedVolatility(F,K,T,discount,marketPrices);
    fineK = linspace(min(K),max(K),201);
    finePrices = mixturePrice(F,fineK,T,model.sigma,model.nu,discount,2e-13);
    modelIV = impliedVolatility(F,fineK,T,discount,finePrices);
    fprintf('Displaying the market-fit and convergence figures...\n');
    plotMarketFit(K,marketIV,fineK,modelIV,bsVolatility);
    plotConvergence(termCounts,errors);
end
fprintf('\nReplication complete. Tables are in the workspace; figures are not saved.\n');

function [best,starts] = calibrate(F,K,T,D,market)
lo = [0.01 1e-5]; hi = [1 5];
seeds = [0.15 0.002;0.15 0.05;0.15 0.5];
options = optimset('Display','off','MaxFunEvals',600,'MaxIter',650,'TolX',3e-6,'TolFun',1e-8);
bestLoss = Inf; best = [NaN NaN]; starts = table;
for j = 1:size(seeds,1)
    y = (log(seeds(j,:))-log(lo))./(log(hi)-log(lo));
    initial = log(y./(1-y));
    [solution,loss,flag] = fminsearch(@objective,initial,options);
    parameters = decode(solution);
    starts = [starts;table(j,parameters(1),parameters(2),sqrt(loss),flag, ...
        'VariableNames',{'Start','Sigma','Nu','RMSE','ExitFlag'})]; %#ok<AGROW>
    if loss<bestLoss, bestLoss=loss; best=parameters; end
end
assert(any(starts.ExitFlag>0),'No calibration start converged.');
    function parameters = decode(x)
        parameters = exp(log(lo)+(log(hi)-log(lo))./(1+exp(-x)));
    end
    function loss = objective(x)
        parameters = decode(x);
        if parameters(1)^2*parameters(2)/2>=1-1e-5
            loss = 1e14; return;
        end
        prices = mixturePrice(F,K,T,parameters(1),parameters(2),D,2e-10);
        loss = mean((prices-market).^2);
        if ~isfinite(loss), loss=1e14; end
    end
end

function prices = mixturePrice(F,K,T,sigma,nu,D,tol)
% Direct normal--gamma probability integrals under the two Esscher measures.
q = T/nu; B = 1-sigma^2*nu/2;
offset = log(F./K)+q*log1p(-sigma^2*nu/2);
base = double(offset>0); base(offset==0)=0.5;
upper = log(q+25*sqrt(q)+150);
waypoints = unique([-60 -40 -20 -10 -5 0 2 4 log(q)+(-8:2:8)/sqrt(max(q,1))]);
waypoints = waypoints(waypoints>-80 & waypoints<upper);
probability = zeros(2,numel(K));
for measure = 0:1
    scale = nu/B^measure;
    probability(measure+1,:) = base+integral(@integrand,-80,upper, ...
        'ArrayValued',true,'Waypoints',waypoints,'AbsTol',tol,'RelTol',tol);
end
prices = D*(F*probability(2,:)-K.*probability(1,:));
    function value = integrand(t)
        g = scale*exp(t);
        d = (offset+measure*sigma^2*g)/(sigma*sqrt(g));
        value = (0.5*erfc(-d/sqrt(2))-base)*exp(q*t-exp(t)-gammaln(q));
    end
end

function out = mixtureReference(m,K,tolerance)
% Conditional-normal price and analytic Greeks integrated against the
% original gamma law. This is independent of the COS/tail calculation.
q = m.T/m.nu; lambda = m.sigma^2*m.nu/2;
location = (m.r+log1p(-lambda)/m.nu)*m.T;
locationVega = -m.T*m.sigma/(1-lambda);
scales = [m.S;1;1/m.S;m.S]; out=zeros(4,numel(K));
upper = log((q+25*sqrt(q)+150)/(1-lambda));
for j = 1:numel(K)
    offset = location-log(K(j)/m.S);
    if K(j)==m.S*exp(location), offset=0; end
    singular = offset==0 && q<=0.5;
    value = integral(@integrand,-740,upper,'ArrayValued',true, ...
        'AbsTol',2e-15,'RelTol',tolerance,'Waypoints',[-150 -80 -45 -30 -20 -12 -7 -3 0 2 4]);
    out(:,j) = value.*scales;
    if singular, out(3,j)=Inf; end
end
    function value = integrand(t)
        g = m.nu*exp(t); sd = m.sigma*sqrt(g);
        d2 = offset/sd; d1 = d2+sd;
        cdf1 = 0.5*erfc(-d1/sqrt(2)); cdf2=0.5*erfc(-d2/sqrt(2));
        logWeight = q*t-exp(t)-gammaln(q);
        w = exp(logWeight-m.r*m.T);
        we = exp(logWeight-m.r*m.T+location+0.5*m.sigma^2*g);
        price = m.S*we*cdf1-K(j)*w*cdf2;
        delta = we*cdf1;
        gamma = 0;
        if ~singular
            gamma = exp(logWeight-m.r*m.T+log(K(j)/m.S^2)-log(m.sigma) ...
                -0.5*(log(2*pi)+log(m.nu)+t)-0.5*d2^2);
        end
        vega = m.S*we*((locationVega+m.sigma*g)*cdf1+sqrt(g)*exp(-0.5*d1^2)/sqrt(2*pi));
        value = [price;delta;gamma;vega]./scales;
    end
end

function density = vgDensity(m,y)
q = m.T/m.nu; lambda = m.sigma^2*m.nu/2;
location = (m.r+log1p(-lambda)/m.nu)*m.T;
z = abs(y-location)/sqrt(lambda); rho=q-0.5;
density = exp(rho*log(z/2)+log(besselk(abs(rho),z,1))-z ...
    -0.5*log(pi*lambda)-gammaln(q));
if q>0.5
    density(z==0) = exp(gammaln(q-0.5)-gammaln(q))/(2*sqrt(pi*lambda));
else
    density(z==0) = Inf;
end
end

function price = blackCall(F,K,T,D,volatility)
sd = volatility*sqrt(T);
d1 = log(F./K)./sd+0.5*sd; d2=d1-sd;
price = D*(F*0.5.*erfc(-d1/sqrt(2))-K.*0.5.*erfc(-d2/sqrt(2)));
end

function vol = impliedVolatility(F,K,T,D,price)
vol = zeros(size(K));
for j = 1:numel(K)
    vol(j) = fzero(@(s)blackCall(F,K(j),T,D,s)-price(j),[0.001 3]);
end
end

function value = evaluate(model,K,N,interval,method)
if method==1
    value = CosMethods.COS(model,K,N,interval);
else
    value = CosMethods.ACCOS(model,K,N,interval,method-1);
end
end

function [first,stable] = passingCounts(errors,tolerance)
tested = (2:numel(errors)).';
hit = find(errors(tested)<=tolerance,1);
first = NaN; stable=NaN;
if isempty(hit), return; end
first = tested(hit);
lastFailure = find(errors(tested)>tolerance,1,'last');
if isempty(lastFailure)
    stable=2;
elseif tested(lastFailure)<tested(end)
    stable=tested(lastFailure)+1;
end
end

function verifyCrossing(model,K,interval,reference,g,method,N,tolerance)
assert(isfinite(N),'No count passes persistently in the tested range.');
for n = max(2,N-1):N
    value = evaluate(model,K,n,interval,method);
    error = max(abs(value(g,:)-reference(g,:)));
    assert((error<=tolerance)==(n==N || N==2),'Direct crossing check failed.');
end
end

function bound = maximumBound(model,K,N,interval,method)
bounds = CosMethods.priceBounds(model,K,N,interval);
bound = max(bounds(:,method));
end

function plotMarketFit(K,observed,fineK,fitted,bsVolatility)
colors = orderedcolors('dye');
fig = figure('Color','w','Name','Alphabet market fit','WindowStyle','normal', ...
    'Units','inches','Position',[1 1 8 4.5]);
ax = axes(fig,'Position',[0.12 0.23 0.84 0.70]); hold(ax,'on');
plot(ax,K,100*observed,'o','Color',colors(1,:),'MarkerFaceColor','w','MarkerSize',4,'LineWidth',1.2);
plot(ax,fineK,100*fitted,'-','Color',colors(2,:),'LineWidth',1.5);
plot(ax,fineK,100*bsVolatility*ones(size(fineK)),'--','Color',colors(3,:),'LineWidth',1.5);
set(ax,'TickLabelInterpreter','latex','FontSize',11,'Box','on','YGrid','on', ...
    'GridAlpha',0.15,'XMinorTick','off','YMinorTick','off');
yticklabels(ax,compose('$%.1f\\%%$',yticks(ax)));
xlabel(ax,'Strike, $K$','Interpreter','latex');
ylabel(ax,'Implied volatility','Interpreter','latex');
legend(ax,{'Observed','Symmetric VG','Black--Scholes'},'Interpreter','latex', ...
    'Location','southoutside','Orientation','horizontal','Box','off','FontSize',11);
end

function plotConvergence(N,errors)
colors = orderedcolors('dye'); styles={'--','-o',':s'};
titles={'Call price $C$','Delta $\Delta$','Gamma $\Gamma$','Vega $\mathcal V$'};
fig = figure('Color','w','Name','Alphabet convergence','WindowStyle','normal', ...
    'Units','inches','Position',[1 1 9 6.5]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for g = 1:4
    ax = nexttile(layout); hold(ax,'on');
    for method = 1:3
        plot(ax,N,max(errors(:,g,method),realmin),styles{method}, ...
            'Color',colors(method,:),'LineWidth',1.8,'MarkerSize',3);
    end
    set(ax,'XScale','log','YScale','log','XLim',[N(1) N(end)], ...
        'XTick',2.^[4 8 12 16],'XTickLabel',{'$2^4$','$2^8$','$2^{12}$','$2^{16}$'}, ...
        'TickLabelInterpreter','latex','FontSize',11,'Box','on','YGrid','on', ...
        'GridAlpha',0.15,'XMinorTick','off','YMinorTick','off');
    title(ax,titles{g},'Interpreter','latex','FontSize',11);
end
xlabel(layout,'Number of COS terms, $N$','Interpreter','latex','FontSize',11);
ylabel(layout,'Maximum absolute error','Interpreter','latex','FontSize',11);
lg = legend(ax,{'COS','AC-COS (leading)','AC-COS (two-term)'}, ...
    'Interpreter','latex','NumColumns',3,'Box','off','FontSize',11);
lg.Layout.Tile = 'south';
end

