% REPLICATE_SIMULATIONS  Numerical experiments for symmetric VG.
% Open this file and press Run. Keep CosMethods.m in the same folder.
% MATLAB R2025a or later; no data, extra toolboxes, or internet required.
% Tables remain in the workspace. Figures open; nothing is saved.
% A full run takes several minutes. The time-limited COS searches depend
% on the machine; NaN means not reached within the tested search.

clearvars;
folder = fileparts(mfilename('fullpath'));
if isempty(folder), folder = pwd; end
addpath(folder);

%% Experiment settings
qValues = [0.1 0.25 0.5 0.75 1 2];
offsets = [-0.1 -0.01 -1e-6 0 1e-6 0.01 0.1];
tolerances = [1e-2 1e-4 1e-6];
plotPowers = 4:20;
searchSeconds = 30;               % Per maturity and tolerance.
maxSearchPower = 30;              % Memory is bounded by block summation.
showFigures = true;
checkWiderIntervals = true;
outputNames = ["Price","Delta","Gamma","Vega"];
metricNames = ["Absolute","Relative"];

referenceRows = [];
referenceCheckRows = [];
intervalRows = [];
countRows = [];
searchRows = [];
widthRows = [];
convergence = NaN(6,3,4,numel(plotPowers));
strikeErrors = NaN(3,3,4,7);
vegaConvergence = NaN(6,3,numel(plotPowers));

%% Reference values, accuracy tables, and convergence curves
for modelIndex = 1:numel(qValues)
    q = qValues(modelIndex);
    model = struct('S',100,'r',0.03,'T',q*0.2,'sigma',0.2,'nu',0.2,'theta',0);
    center = (model.r+log1p(-0.004)/model.nu)*model.T;
    K = model.S*exp(center+offsets);
    referenceResult = ac_test_reference(model,K,2e-13);
    reference = referenceResult.value;
    % Original normal-gamma integration checks the Esscher probabilities
    % and Bessel-density reference independently of any COS expansion.
    independent = mixtureReference(model,K,2.5e-14);
    gap = abs(reference-independent);
    gap(~isfinite(reference)) = NaN;
    referenceCheckRows = [referenceCheckRows; q max(gap,[],2,'omitnan').']; %#ok<AGROW>
    assert(all(max(gap./max(1,abs(reference)),[],2,'omitnan')<1e-9), ...
        'Independent references disagree.');
    referenceRows = [referenceRows; repmat(q,7,1) offsets.' K.' reference.']; %#ok<AGROW>

    for toleranceIndex = 1:numel(tolerances)
        tolerance = tolerances(toleranceIndex);
        prepared = prepare_normalized(model,K,tolerance);
        intervalRows = [intervalRows; q tolerance prepared.ab]; %#ok<AGROW>
        firstPassing = NaN(3,4,2);
        sumValue = zeros(4,7);
        compensation = sumValue;
        nextFrequency = 0;
        started = tic;
        lastN = 0;
        % The 1e-4 interval supplies the main convergence and strike figures;
        % the 1e-6 interval supplies the additional Vega convergence results.
        requiredPower = 4;
        if tolerance<=1e-4, requiredPower = max(plotPowers); end

        for power = 4:maxSearchPower
            N = 2^power;
            complete = true;
            while nextFrequency<N
                if toc(started)>=searchSeconds && power>requiredPower
                    complete = false;
                    break
                end
                last = min(N-1,nextFrequency+32767);
                increment = cos_block(prepared,K,nextFrequency,last);
                adjusted = increment-compensation;
                updated = sumValue+adjusted;
                compensation = (updated-sumValue)-adjusted;
                sumValue = updated;
                nextFrequency = last+1;
            end
            if ~complete, break; end
            lastN = N;
            [leading,second] = CosMethods.correction(model,K,N,prepared.ab);
            approximations = cat(3,sumValue,sumValue+leading,sumValue+leading+second);
            for method = 1:3
                absolute = abs(approximations(:,:,method)-reference);
                absolute(~isfinite(reference)) = NaN;
                errors = [max(absolute,[],2,'omitnan'), ...
                    max(absolute./abs(reference),[],2,'omitnan')];
                for output = 1:4
                    for metric = 1:2
                        if isnan(firstPassing(method,output,metric)) && errors(output,metric)<=tolerance
                            firstPassing(method,output,metric) = N;
                        end
                    end
                end
                if power<=max(plotPowers)
                    if tolerance==1e-4
                        convergence(modelIndex,method,:,power-3) = errors(:,1);
                        if modelIndex==1 && ismember(power,[6 10 12])
                            index = find([6 10 12]==power);
                            strikeErrors(index,method,:,:) = reshape(absolute,1,1,4,7);
                        end
                    end
                    if tolerance==1e-6
                        vegaConvergence(modelIndex,method,power-3) = errors(4,1);
                    end
                end
            end
            if all(isfinite(firstPassing),'all') && power>=requiredPower, break; end
        end
        searchRows = [searchRows; q tolerance lastN toc(started)]; %#ok<AGROW>
        for output = 1:4
            for metric = 1:2
                counts = firstPassing(:,output,metric).';
                countRows = [countRows; q tolerance output metric counts log2(counts)]; %#ok<AGROW>
            end
        end
        fprintf('q=%.2f, tolerance=%g: searched through N=2^%g in %.1f seconds.\n', ...
            q,tolerance,log2(lastN),toc(started));

        %% Widen the same interval and recheck the Greek tolerances
        if checkWiderIntervals
            for factor = [1.25 1.5 2]
                wider = center+factor*(prepared.ab-center);
                for order = 1:2
                    for output = 2:4
                        for metric = 1:2
                            initial = firstPassing(order+1,output,metric);
                            if ~isfinite(initial), continue; end
                            N = ceil(factor*initial);  % Preserve the starting frequency.
                            for refinement = 0:3
                                value = CosMethods.ACCOS(model,K,N,wider,order);
                                good = isfinite(reference(output,:));
                                error = abs(value(output,good)-reference(output,good));
                                if metric==2, error = error./abs(reference(output,good)); end
                                maximum = max(error);
                                if maximum<=tolerance || refinement==3, break; end
                                N = 2*N;
                            end
                            widthRows = [widthRows; q tolerance factor order output metric ...
                                initial N maximum maximum<=tolerance]; %#ok<AGROW>
                        end
                    end
                end
            end
        end
    end
end

%% Display the tables (NaN counts are unresolved searches, not failures)
references = array2table(referenceRows,'VariableNames', ...
    {'q','Offset','Strike','Price','Delta','Gamma','Vega'});
referenceChecks = array2table(referenceCheckRows,'VariableNames', ...
    {'q','Price','Delta','Gamma','Vega'});
intervals = array2table(intervalRows,'VariableNames',{'q','Tolerance','a','b'});
accuracy = array2table(countRows,'VariableNames', ...
    {'q','Tolerance','Output','Metric','COS_N','Leading_N','TwoTerm_N', ...
    'COS_Power','Leading_Power','TwoTerm_Power'});
accuracy.Output = reshape(outputNames(accuracy.Output),[],1);
accuracy.Metric = reshape(metricNames(accuracy.Metric),[],1);
searchStatus = array2table(searchRows,'VariableNames', ...
    {'q','Tolerance','LastN','Seconds'});
disp(referenceChecks);
disp(accuracy);
disp(searchStatus);
if checkWiderIntervals
    intervalChecks = array2table(widthRows,'VariableNames', ...
        {'q','Tolerance','WidthFactor','Order','Output','Metric','InitialN','N','Error','Pass'});
    intervalChecks.Output = reshape(outputNames(intervalChecks.Output),[],1);
    intervalChecks.Metric = reshape(metricNames(intervalChecks.Metric),[],1);
    disp(intervalChecks);
end

%% Spectral filtering comparison at q=0.75
filterPowers = 1:16;
filterOffsets = [0 0.01];
filterModel = struct('S',100,'r',0.03,'T',0.75*0.2,'sigma',0.2,'nu',0.2,'theta',0);
filterCenter = (filterModel.r+log1p(-0.004)/filterModel.nu)*filterModel.T;
% Select the interval with all seven original strikes, as in the paper.
filterInterval = prepare_normalized(filterModel,100*exp(filterCenter+offsets),1e-6);
filterErrors = gammaErrors(2.^filterPowers,filterOffsets,0.75, ...
    diff(filterInterval.ab),6,100,0.03,0.2,0.2);
filterRows = [];
for strike = 1:2
    counts = NaN(1,3);
    for method = 1:3
        passing = find(filterErrors(:,strike,method)<=1e-6,1);
        if ~isempty(passing), counts(method) = 2^filterPowers(passing); end
    end
    filterRows = [filterRows; filterOffsets(strike) counts]; %#ok<AGROW>
end
filterCounts = array2table(filterRows,'VariableNames',{'Offset','COS','FilteredCOS','LeadingAC'});
disp(filterCounts);

%% Figures
if showFigures
    plotConvergence(convergence,vegaConvergence,qValues,plotPowers);
    plotStrikes(strikeErrors,1);
    plotStrikes(strikeErrors,2);
    plotFiltering(filterErrors,filterPowers,filterOffsets);
end
fprintf('Simulation replication complete. No files were created.\n');


function plotConvergence(errors,vegaErrors,qs,powers)
colors = orderedcolors('dye');
figure('Name','COS convergence','Color','w','WindowStyle','normal');
layout = tiledlayout(2,3,'TileSpacing','compact');
for j = 1:numel(qs)
    ax = nexttile(layout); hold(ax,'on');
    for g = 1:4
        loglog(ax,2.^powers,reshape(errors(j,1,g,:),1,[]),'--','Color',colors(g,:));
        loglog(ax,2.^powers,reshape(errors(j,2,g,:),1,[]),'-','Color',colors(g,:));
    end
    loglog(ax,2.^powers,reshape(errors(j,3,4,:),1,[]),':','Color',colors(4,:));
    formatAxes(ax);
    set(ax,'XScale','log','YScale','log');
    title(ax,sprintf('$q=%.2f$',qs(j)),'Interpreter','latex');
end
xlabel(layout,'Number of terms, $N$','Interpreter','latex');
ylabel(layout,'Maximum absolute error','Interpreter','latex');
lg = legend(ax,{'Price: COS','Price: leading','Delta: COS','Delta: leading', ...
    'Gamma: COS','Gamma: leading','Vega: COS','Vega: leading','Vega: two-term'}, ...
    'Interpreter','latex','Location','southoutside','NumColumns',3);
    lg.Layout.Tile = 'south';
figure('Name','Two-term Vega convergence','Color','w','WindowStyle','normal');
layout = tiledlayout(2,3,'TileSpacing','compact');
for j = 1:numel(qs)
    ax = nexttile(layout); hold(ax,'on');
    for method = 1:3
        loglog(ax,2.^powers,reshape(vegaErrors(j,method,:),1,[]),'Color',colors(method,:));
    end
    formatAxes(ax); set(ax,'XScale','log','YScale','log');
    title(ax,sprintf('$q=%.2f$',qs(j)),'Interpreter','latex');
end
xlabel(layout,'Number of terms, $N$','Interpreter','latex');
ylabel(layout,'Maximum absolute Vega error','Interpreter','latex');
lg = legend(ax,{'COS','Leading AC-COS','Two-term AC-COS'},'Interpreter','latex','Location','southoutside');
    lg.Layout.Tile = 'south';
end

function plotStrikes(errors,order)
colors = orderedcolors('dye');
names = {'Price','Delta','Gamma','Vega'};
figure('Name',sprintf('Strike dependence: correction order %d',order), ...
    'Color','w','WindowStyle','normal');
layout = tiledlayout(2,2,'TileSpacing','compact');
for g = 1:4
    ax = nexttile(layout); hold(ax,'on');
    for j = 1:3
        plot(ax,1:7,reshape(errors(j,1,g,:),1,7),'--s','Color',colors(j,:));
        plot(ax,1:7,reshape(errors(j,order+1,g,:),1,7),'-o','Color',colors(j,:));
    end
    formatAxes(ax); set(ax,'YScale','log','XTick',1:7, ...
        'XTickLabel',{'$-10^{-1}$','$-10^{-2}$','$-10^{-6}$','$0$','$10^{-6}$','$10^{-2}$','$10^{-1}$'});
    title(ax,names{g},'Interpreter','latex');
end
xlabel(layout,'Log-strike offset, $c-\mu T$','Interpreter','latex');
ylabel(layout,'Absolute error','Interpreter','latex');
lg = legend(ax,{'$N=2^6$: COS','$N=2^6$: AC-COS','$N=2^{10}$: COS', ...
    '$N=2^{10}$: AC-COS','$N=2^{12}$: COS','$N=2^{12}$: AC-COS'}, ...
    'Interpreter','latex','Location','southoutside','NumColumns',2);
    lg.Layout.Tile = 'south';
end

function plotFiltering(errors,powers,offsets)
colors = orderedcolors('dye');
figure('Name','Gamma filtering comparison','Color','w','WindowStyle','normal');
layout = tiledlayout(1,2,'TileSpacing','compact');
for j = 1:2
    ax = nexttile(layout); hold(ax,'on');
    for method = 1:3
        loglog(ax,2.^powers,errors(:,j,method),'-o','Color',colors(method,:),'MarkerSize',3);
    end
    formatAxes(ax); set(ax,'XScale','log','YScale','log');
    title(ax,sprintf('$c-\\mu T=%g$',offsets(j)),'Interpreter','latex');
end
xlabel(layout,'Number of terms, $N$','Interpreter','latex');
ylabel(layout,'Absolute spectral Gamma error','Interpreter','latex');
lg = legend(ax,{'COS','Filtered COS','Leading AC-COS'},'Interpreter','latex','Location','southoutside');
    lg.Layout.Tile = 'south';
end

function formatAxes(ax)
set(ax,'TickLabelInterpreter','latex','FontSize',12,'LineWidth',1, ...
    'Box','on','YGrid','on','GridAlpha',0.15,'XMinorTick','off','YMinorTick','off');
end

%% Local numerical helpers
function p=prepare_normalized(m,K,tol)
    assert(m.theta==0);
    lambda=m.sigma^2*m.nu/2;
    assert(lambda>0&&lambda<1);

    % Convert the common normalized tolerance into output-specific absolute budgets.
    scale=[m.S;1;1/m.S;m.S];

    ip=choose_interval_analytic(m,K,.01*tol*scale);

    p=struct('m',m,'lambda',lambda,'q',m.T/m.nu,'loc',(m.r+log(1-lambda)/m.nu)*m.T,'ld',-m.T*m.sigma/(1-lambda),'ab',ip.ab);
end

function p=choose_interval_analytic(m,K,target)
    % Exponential-tail interval selection used in the original experiments.
    gap=1-m.theta*m.nu-.5*m.sigma^2*m.nu;
    assert(gap>0);
    q=m.T/m.nu;
    loc=(m.r+log(gap)/m.nu)*m.T;

    v=sqrt(m.theta^2+2*m.sigma^2/m.nu);
    lp=(v-m.theta)/m.sigma^2;
    lm=(v+m.theta)/m.sigma^2;
    c=log(K/m.S);
    d=exp(-m.r*m.T);

    eps=min(.001,min(target(2),target(4)*m.sigma/(20*max(K))))/max(1,d*max(K/m.S));

    lg=@(t)-q*(log1p(-t/lp)+log1p(t/lm));
    tl=.85*lm;
    tr=.85*lp;

    ab=[min([loc-(lg(-tl)-log(eps))/tl,c-.02]),max([loc+(lg(tr)-log(eps))/tr,c+.02])];
    history=[];

    for it=1:30
        b=interval_budget_analytic(m,K,ab);
        r=max(b./target,[],'all');
        history=[history;ab r]; %#ok<AGROW>

        if r<=1
            break;
        end
        ab=loc+1.18*(ab-loc);
    end
    assert(r<=1,'Interval budget not met');
    best=ab;
    bb=b;

    % Predict a contraction from the envelope's exponential rate, then verify it.
    expo=min(lm*(loc-ab(1)),lp*(ab(2)-loc));
    fac=min(.98,max(.5,1+log(max(r,realmin)/.6)/expo));
    hi=1;

    for it=1:3
        trial=loc+fac*(ab-loc);

        if trial(1)<min(c)&&trial(2)>max(c)
            b=interval_budget_analytic(m,K,trial);
            rt=max(b./target,[],'all');
            history=[history;trial rt]; %#ok<AGROW>

            if rt<=1
                best=trial;
                bb=b;
                break;
            end
        end
        lo=fac;
        fac=(lo+hi)/2;
    end
    p=struct('ab',best,'bound',bb,'history',history,'evaluations',size(history,1));
end

function b=interval_budget_analytic(m,K,ab)
    % Analytic localized VG density-score envelope: no score quadrature.
    % Ordinary floating-point evaluation, not directed-rounding certification.
    base=image_mass_bounds_fast(m,K,ab);
    q=m.T/m.nu;

    gap=1-m.theta*m.nu-.5*m.sigma^2*m.nu;
    assert(gap>0);

    mu=(m.r+log(gap)/m.nu)*m.T;
    mud=-m.T*m.sigma/gap;

    v=sqrt(m.theta^2+2*m.sigma^2/m.nu);
    vd=2*m.sigma/(m.nu*v);

    lp=(v-m.theta)/m.sigma^2;
    lm=(v+m.theta)/m.sigma^2;

    lpd=vd/m.sigma^2-2*lp/m.sigma;
    lmd=vd/m.sigma^2-2*lm/m.sigma;

    c0=q*(lpd/lp+lmd/lm);

    right=score_mass(ab(2)-mu,lp,q,lp,lm,lpd,lpd+lmd,c0+lp*mud,mud);

    left=score_mass(mu-ab(1),lm,q,lp,lm,lmd,lpd+lmd,c0-lm*mud,mud);

    b=[base;exp(-m.r*m.T)*K*(right+left)*(1+1e-12)];
end
function v=score_mass(r,lambda,q,lp,lm,ld,sumd,c0,md)
    a=max(q-1,0);
    beta=lambda-a/r;
    d=lp+lm-a/r;

    if r<=0||beta<=0||d<=0
        v=Inf;
        return;
    end
    logf=q*(log(lp)+log(lm))-gammaln(q)+(q-1)*log(r)-q*log(d)-lambda*r;

    A=abs(c0)+abs(ld)*r+abs(q-1)*abs(md)/r+abs(sumd)*q/d;

    v=exp(logf)*(A/beta+abs(ld)/beta^2);
end

function z=image_mass_bounds_fast(m,K,ab)
    % Gamma-convolution envelopes used to choose the original experiment intervals.
    q=m.T/m.nu;
    mu=(m.r+log(1-m.theta*m.nu-.5*m.sigma^2*m.nu)/m.nu)*m.T;

    v=sqrt(m.theta^2+2*m.sigma^2/m.nu);
    lp=(v-m.theta)/m.sigma^2;
    lm=(v+m.theta)/m.sigma^2;

    a=ab(1);
    b=ab(2);
    L=b-a;
    c=log(K/m.S);

    left=mass(mu-a,lm,q,lp,lm);
    right=mass(b-mu,lp,q,lp,lm);
    prob=min(1,left+right);

    f=images(mu-c+2*L,lm,q,lp,lm,L)+images(mu-2*a+c,lm,q,lp,lm,L)+images(c+2*L-mu,lp,q,lp,lm,L)+images(2*b-c-mu,lp,q,lp,lm,L);

    d=exp(-m.r*m.T);
    z=[d*K*prob;d*K/m.S*prob;d*K/m.S^2.*f];
end
function b=mass(r,l,q,lp,lm)
    v=max(q-1,0);
    beta=l-v/r;
    if r<=0||beta<=0
        b=1;
        return;
    end
    lb=q*(log(lp)+log(lm))-gammaln(q)+(q-1)*log(r)-q*log(lp+lm-v/r)-l*r;

    b=min(1,exp(lb-log(beta)));
end
function b=images(r,l,q,lp,lm,L)
    v=max(q-1,0);
    beta=l-v./r;
    b=Inf(size(r));
    ok=r>0&beta>0;

    b(ok)=exp(q*(log(lp)+log(lm))-gammaln(q)+(q-1)*log(r(ok))-q*log(lp+lm-v./r(ok))-l*r(ok))./(-expm1(-2*L*beta(ok)));
end

function value=cos_block(p,K,first,last)
    % A finite block of exactly the manuscript's differentiated call COS sum.
    m=p.m;
    a=p.ab(1);
    b=p.ab(2);
    L=b-a;
    h=pi/L;
    c=log(K/m.S);

    k=(first:last).';
    u=k*h;
    cs=cos(u*(c-a));
    sn=sin(u*(c-a));

    amp=(1+p.lambda*u.^2).^(-p.q);
    w=amp.*cos(u*(p.loc-a));

    dw=-p.ld*u.*amp.*sin(u*(p.loc-a))-2*p.q*p.lambda/m.sigma*u.^2.*(1+p.lambda*u.^2).^(-p.q-1).*cos(u*(p.loc-a));

    alt=(-1).^k;
    den=1+u.^2;

    V=(m.S*exp(b)*alt-K.*cs)./den+K.*sn./(max(u,realmin).*den);

    VD=(exp(b)*alt-(K/m.S).*(cs+u.*sn))./den;

    if first==0
        w(1)=w(1)/2;
        V(1,:)=m.S*(exp(b)-exp(c))-K.*(b-c);
    end
    value=exp(-m.r*m.T)*(2/L)*[w.'*V;w.'*VD;(K/m.S^2).*(w.'*cs);dw.'*V];
end

function o=ac_test_reference(m,K,tol)
    % Normal-gamma/Esscher probability quadrature; analytic parameter derivative.
    if nargin<3
        tol=2e-12;
    end
    B=1-m.theta*m.nu-.5*m.sigma^2*m.nu;
    assert(B>0);

    q=m.T/m.nu;
    loc=(m.r+log(B)/m.nu)*m.T;
    locd=-m.T*m.sigma/B;

    c=log(K/m.S);
    off=loc-c;
    off(K==m.S*exp(loc))=0;

    prob=zeros(2,numel(K));
    v=zeros(size(K));

    for j=1:numel(K)
        base=double(off(j)>0);
        if off(j)==0
            base=.5;
        end
        for measure=0:1
            scale=m.nu/B^measure;
            th=m.theta+measure*m.sigma^2;

            fun=@(z)(.5*erfc(-(off(j)+th*scale*exp(z))./(m.sigma*sqrt(2*scale*exp(z))))-base).*exp(q*z-exp(z)-gammaln(q));

            prob(measure+1,j)=base+integral(fun,-740,log(160),'Waypoints',[-150 -80 -40 -30 -20 -10 -5 0 2 4],'AbsTol',tol,'RelTol',tol);
        end
        fun=@(z)vf(z,off(j),base,m,q,B,locd);

        v(j)=m.S*integral(fun,-740,log(160),'Waypoints',[-150 -80 -40 -30 -20 -10 -5 0 2 4],'AbsTol',tol/m.S,'RelTol',tol);
    end
    mm=m;
    mm.div=0;
    f=ac_test_density(mm,c);
    f(off==0 & q<=.5)=Inf;

    if q>.5
        f(off==0)=exp(gammaln(q-.5)-gammaln(q)-log(m.sigma)-.5*log(2*pi)-q*log(m.nu)-(q-.5)*log(m.theta^2/(2*m.sigma^2)+1/m.nu));
    end
    o.value=[m.S*prob(2,:)-K*exp(-m.r*m.T).*prob(1,:);prob(2,:);exp(-m.r*m.T)*K/m.S^2.*f;v];
end
function v=vf(z,off,base,m,q,B,locd)
    y=exp(z);
    g=m.nu/B*y;
    sd=m.sigma*sqrt(g);
    d1=(off+(m.theta+m.sigma^2)*g)./sd;

    v=((locd+m.sigma*g).*(.5*erfc(-d1/sqrt(2))-base)+sqrt(g).*exp(-d1.^2/2)/sqrt(2*pi)).*exp(q*z-y-gammaln(q));
end

function f=ac_test_density(m,x)
    p=m.T/m.nu;
    mu=(m.r-m.div+log(1-m.theta*m.nu-.5*m.sigma^2*m.nu)/m.nu)*m.T;

    y=x-mu;
    A=y.^2/(2*m.sigma^2);
    B=m.theta^2/(2*m.sigma^2)+1/m.nu;

    z=2*sqrt(A*B);

    logf=log(2)-log(m.sigma)-.5*log(2*pi)-p*log(m.nu)-gammaln(p)...
    +m.theta*y/m.sigma^2+.5*(p-.5)*log(A/B)+log(besselk(abs(p-.5),z,1))-z;

    f=exp(logf);
    ix=y==0;

    if p>.5
        f(ix)=exp(gammaln(p-.5)-gammaln(p)-log(m.sigma)-.5*log(2*pi)-p*log(m.nu)- (p-.5)*log(B));

    else
        f(ix)=Inf;
    end
end

function out = mixtureReference(m,K,tolerance)
    % Conditional-normal price and analytic Greeks integrated against the
    % original gamma law. This is independent of the COS/tail calculation.
    q = m.T/m.nu;
    lambda = m.sigma^2*m.nu/2;

    location = (m.r+log1p(-lambda)/m.nu)*m.T;

    locationVega = -m.T*m.sigma/(1-lambda);

    scales = [m.S;1;1/m.S;m.S];
    out=zeros(4,numel(K));

    upper = log((q+25*sqrt(q)+150)/(1-lambda));

    for j = 1:numel(K)
        offset = location-log(K(j)/m.S);

        if K(j)==m.S*exp(location)
            offset=0;
        end
        singular = offset==0 && q<=0.5;

        value = integral(@integrand,-740,upper,'ArrayValued',true, ...
        'AbsTol',2e-15,'RelTol',tolerance,'Waypoints',[-150 -80 -45 -30 -20 -12 -7 -3 0 2 4]);

        out(:,j) = value.*scales;

        if singular
            out(3,j)=Inf;
        end
    end
    function value = integrand(t)
        g = m.nu*exp(t);
        sd = m.sigma*sqrt(g);

        d2 = offset/sd;
        d1 = d2+sd;

        cdf1 = 0.5*erfc(-d1/sqrt(2));
        cdf2=0.5*erfc(-d2/sqrt(2));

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

function E = gammaErrors(Ns,offsets,q,L,filterOrder,S0,r,sigma,nu)
    % The return interval is centered at mu*T. The k=0 term has half weight.
    assert(q > 0.5,'This figure includes the centered strike, which requires q > 1/2.');

    assert(all(abs(offsets) < L/2),'Strike offsets must lie strictly inside the interval.');

    T = q*nu;

    lambda = sigma^2*nu/2;

    center = (r + log1p(-lambda)/nu)*T;

    h = pi/L;

    K = S0*exp(center + offsets);

    scale = exp(-r*T)*K/S0^2;

    reference = scale.*foldedDensity(offsets,L,lambda,q,6);

    E = zeros(numel(Ns),numel(offsets),3);

    tailScale = (2/L)*scale*(lambda*(2*h)^2)^(-q);

    for n = 1:numel(Ns)
        N = Ns(n);

        % Odd COS coefficients vanish. At even k, cos(k*alpha)*cos(k*beta)
        % equals cos(pi*k*delta/L). N counts both odd and even frequencies.
        k = (0:2:N-1).';

        terms = (1 + lambda*(h*k).^2).^(-q).*cospi(k*(offsets/L));

        terms(1,:) = 0.5;

        conventional = (2/L)*scale.*pairSum(terms);

        weight = exp(log(eps('double'))*(k/N).^filterOrder);

        filtered = (2/L)*scale.*pairSum(terms.*weight);

        % Writing k=2j puts the first omitted even frequency at j=ceil(N/2).
        tail = cosineTail(2*q,ceil(N/2),2*h*offsets,0.16);

        corrected = conventional + tailScale.*tail;

        E(n,:,1) = abs(reference-conventional);

        E(n,:,2) = abs(reference-filtered);

        E(n,:,3) = abs(reference-corrected);
    end
end

function total = pairSum(terms)
    % Each column has a power-of-two number of terms. Sum in balanced pairs.
    while size(terms,1) > 1
        terms = terms(1:2:end,:) + terms(2:2:end,:);
    end
    total = terms;
end

function density = foldedDensity(delta,L,lambda,q,periods)
    % Infinite COS density from the translated and reflected VG densities.
    shifts = 2*L*(-periods:periods).';

    density = sum(filterDensity(delta + shifts,lambda,q),1) ...
    + sum(filterDensity(-L-delta + shifts,lambda,q),1);
end

function f = filterDensity(x,lambda,q)
    z = abs(x)/sqrt(lambda);

    f = zeros(size(z));

    nz = z > 0;

    f(~nz) = gamma(q-0.5)/(2*sqrt(pi*lambda)*gamma(q));

    f(nz) = exp((q-0.5)*log(z(nz)/2) + log(besselk(abs(q-0.5),z(nz),1)) ...
    - z(nz) - 0.5*log(pi*lambda) - gammaln(q));
end

function result = cosineTail(s,N,phase,step)
    % Sum cos(j*phase)/j^s for j>=N. Zero phase uses Euler--Maclaurin;
    % other phases use the scaled Laplace integral for the Lerch tail.
    result = zeros(size(phase));

    zero = phase == 0;

    if any(zero)
        H = max(32,N);

        result(zero) = sum((N:H-1).^(-s)) + H^(-s)*(H/(s-1) + 0.5 ...
        + s/(12*H) - prod(s+(0:2))/(720*H^3) ...
        + prod(s+(0:4))/(30240*H^5) - prod(s+(0:6))/(1209600*H^7));
    end
    p = phase(~zero);

    if isempty(p)
        return;
    end
    lower = log(min(1,N*min(abs(p)))) - 42/s;

    t = step*(floor(lower/step):ceil(log(90)/step)).';

    y = exp(t);

    w = step*exp(s*t-y-gammaln(s)-s*log(N));

    denominator = -expm1(-y/N) + exp(-y/N).*(2*sin(p/2).^2-1i*sin(p));

    result(~zero) = real(exp(1i*N*p).*sum(w./denominator,1));
end
