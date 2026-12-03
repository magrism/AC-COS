% REPLICATE_TIMING  Separate-output computational cost experiment.
% Open and Run in MATLAB R2025a or later. No input data or toolbox required.
% Tables are displayed and a figure opens. Nothing is written to disk.
% Each evaluation returns ONE selected output at all seven strikes.
% Baseline includes fresh interval selection and coefficient preparation.
% Correction includes tail evaluation, assembly, and addition to the result.
% Total is the sum of the separately measured costs, as in the paper.
% Times depend on the machine and current load; reference calculations and
% validation checks are performed outside the timed sections.
% Local single-output formulas avoid timing the other three outputs; they
% are checked against the joint COS and correction formulas before timing.

clearvars;
%% Settings
termCounts = 2.^[4 8 12 16];
warmupCalls = 20;
batchSize = 1000;
repetitions = 3;                  % Report the median of repeated batches.
showFigures = true;
outputNames = ["Price","Delta","Gamma","Vega"];
model = struct('S',100,'r',0.03,'T',0.2,'sigma',0.2,'nu',0.2,'theta',0);
center = (model.r+log1p(-0.004)/model.nu)*model.T;
K = model.S*exp(center+[-0.1 -0.01 -1e-6 0 1e-6 0.01 0.1]);
intervalTolerance = 1e-4;
rows = [];
batchRows = [];

%% Warm up, then measure each output independently
for output = 1:4
    for N = termCounts
        prepared = prepare_normalized(model,K,intervalTolerance);
        allOutputs = text_engine(prepared,K,N,false);
        correctedOutputs = text_engine(prepared,K,N,true);
        baseValue = single_cos(prepared,K,N,output);
        correction = single_tail(prepared,K,N,output);
        assert(max(abs(baseValue-allOutputs(output,:)))<1e-9);
        assert(max(abs(baseValue+correction-correctedOutputs(output,:)))<1e-9);
        for call = 1:warmupCalls
            prepared = prepare_normalized(model,K,intervalTolerance);
            value = single_cos(prepared,K,N,output);
            value = value+single_tail(prepared,K,N,output);
        end
        baseTimes = zeros(repetitions,1);
        extraTimes = zeros(repetitions,1);
        for repeat = 1:repetitions
            started = tic;
            for call = 1:batchSize
                prepared = prepare_normalized(model,K,intervalTolerance);
                value = single_cos(prepared,K,N,output);
            end
            baseTimes(repeat) = 1000*toc(started)/batchSize;
            started = tic;
            for call = 1:batchSize
                corrected = value+single_tail(prepared,K,N,output);
            end
            extraTimes(repeat) = 1000*toc(started)/batchSize;
            assert(all(isfinite(corrected)));
            batchRows = [batchRows; output N repeat baseTimes(repeat) extraTimes(repeat)]; %#ok<AGROW>
        end
        baseline = median(baseTimes);
        extra = median(extraTimes);
        rows = [rows; output N baseline extra baseline+extra 100*extra/baseline]; %#ok<AGROW>
        fprintf('%s, N=%d: COS %.4f ms, correction %.4f ms.\n', ...
            outputNames(output),N,baseline,extra);
    end
end

%% Display timings in milliseconds per seven-strike evaluation
timings = array2table(rows,'VariableNames', ...
    {'Output','N','COS_ms','Correction_ms','Total_ms','AdditionalPercent'});
timings.Output = reshape(outputNames(timings.Output),[],1);
batches = array2table(batchRows,'VariableNames', ...
    {'Output','N','Repeat','COS_ms','Correction_ms'});
batches.Output = reshape(outputNames(batches.Output),[],1);
disp(timings);
fprintf('MATLAB %s, %s; %d calls per batch, %d batches.\n', ...
    version,computer,batchSize,repetitions);

if showFigures
    colors = orderedcolors('dye');
    figure('Name','Computational cost','Color','w','WindowStyle','normal');
    layout = tiledlayout(2,2,'TileSpacing','compact');
    for output = 1:4
        ax = nexttile(layout);
        selected = rows(:,1)==output;
        loglog(ax,rows(selected,2),rows(selected,3),'-o','Color',colors(1,:)); hold(ax,'on');
        loglog(ax,rows(selected,2),rows(selected,4),'-s','Color',colors(2,:));
        loglog(ax,rows(selected,2),rows(selected,5),'--','Color',colors(3,:));
        set(ax,'TickLabelInterpreter','latex','FontSize',12,'Box','on', ...
            'YGrid','on','GridAlpha',0.15,'XMinorTick','off','YMinorTick','off');
        title(ax,outputNames(output),'Interpreter','latex');
    end
    xlabel(layout,'Number of terms, $N$','Interpreter','latex');
    ylabel(layout,'Milliseconds per evaluation','Interpreter','latex');
    lg = legend(ax,{'COS','Additional correction','Total'},'Interpreter','latex','Location','southoutside');
    lg.Layout.Tile = 'south';
end
fprintf('Timing replication complete. No files were created.\n');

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

function out=text_engine(p,K,N,corrected)
    % Exactly the leading symmetric-VG call corrections in the manuscript.
    m=p.m;
    a=p.ab(1);
    b=p.ab(2);
    L=b-a;
    h=pi/L;
    c=log(K/m.S);

    u=(0:N-1).'*h;
    cs=cos(u*(c-a));
    sn=sin(u*(c-a));

    amp=(1+p.lambda*u.^2).^(-p.q);
    alpha=h*(p.loc-a);

    w=amp.*cos(u*(p.loc-a));
    w(1)=w(1)/2;

    dw=-p.ld*u.*amp.*sin(u*(p.loc-a))-2*p.q*p.lambda/m.sigma*u.^2.*(1+p.lambda*u.^2).^(-p.q-1).*cos(u*(p.loc-a));

    alt=(-1).^(0:N-1).';
    den=1+u.^2;

    % H = (2/L)*V. Cancel the two O(1/u) payoff terms analytically.
    V=(m.S*exp(b)*alt-K.*cs)./den+K.*sn./(max(u,realmin).*den);

    V(1,:)=m.S*(exp(b)-exp(c))-K.*(b-c);

    VD=(exp(b)*alt-(K/m.S).*(cs+u.*sn))./den;

    disc=exp(-m.r*m.T);

    value=disc*[w.'*V;w.'*VD;(K/m.S^2).*(w.'*cs);dw.'*V]*(2/L);

    % The price/Delta/Vega sums above use V=(L/2)H and w=amplitude.
    % Their normalization is 2/L, as in Ahat=(2/L)*amplitude.
    if corrected
        off=p.loc-c;
        off(K==m.S*exp(p.loc))=0;

        phase=[h*(p.loc+c-2*a),h*off,alpha+pi];
        n=numel(K);

        tails=text_tail(2*p.q+(0:2),N,phase,.16,eye(3));

        plus=tails(:,1:n);
        minus=tails(:,n+1:2*n);
        bound=tails(:,end);

        A=p.lambda^(-p.q);
        base=disc*A/L;

        Rprice=base*h^(-2*p.q-2)*(2*m.S*exp(b)*real(bound(3))-K.*real(plus(3,:)+minus(3,:)));

        Rdelta=-base*(K/m.S)*h^(-2*p.q-1).*imag(plus(2,:)-minus(2,:));

        Rgamma=base*(K/m.S^2)*h^(-2*p.q).*real(plus(1,:)+minus(1,:));

        Dv=-base*p.ld*h^(-2*p.q-1);

        Rvega=Dv*(2*m.S*exp(b)*imag(bound(2))-K.*imag(plus(2,:)+minus(2,:)));

        value=value+[Rprice;Rdelta;Rgamma;Rvega];

        value(3,off==0&2*p.q<=1)=Inf;
    end
    out=value;
end

function [mixed,nodes]=text_tail(s,M,phase,step,W)
    % Evaluate only the correction combinations used by the Greeks. For broad
    % batches combine real quadrature weights before the complex matrix product;
    % for narrow batches retain the cheaper small full-tail multiplication.
    step=min(step,.20);
    s=s(:);
    phase=phase(:).';
    wrap=abs(phase)>pi;

    phase(wrap)=mod(phase(wrap)+pi,2*pi)-pi;

    mixed=complex(zeros(size(W,1),numel(phase)));
    nodes=0;
    zero=phase==0;

    if any(zero)
        valid=s>1;

        % Divergent leading Gamma contributions are restored by evaluate().
        mixed(:,zero)=repmat(W(:,valid)*hurwitzZeta(s(valid),M),1,nnz(zero));
    end
    remain=find(~zero);
    if isempty(remain)
        return;
    end
    ph=phase(remain);
    step=min(step,.90/sqrt(max(s)));
    small=min(abs(ph));

    low=log(min(1,M*small)*1e-4);
    high=log(max(90,max(s)+16*sqrt(max(s))+50));

    t=(floor(low/step):ceil(high/step))*step;
    y=exp(t);
    y0=y(1);

    weights=zeros(numel(s),numel(t));
    weights(1,:)=exp(s(1)*t-y-gammaln(s(1)))*step;

    for j=2:numel(s)
        weights(j,:)=weights(j-1,:).*y/(s(j)-1);
    end
    % Separate the real decay and phase: one real exponential per node instead
    % of one complex expm1 per node/strike pair. Half-angle sine avoids 1-cos
    % cancellation at small phases; expm1 preserves the small real decay.
    phaseSin=sin(ph);
    phaseLoss=2*sin(ph/2).^2;

    decayLoss=-expm1(-y.'/M);
    decay=exp(-y.'/M);

    den=1./complex(decayLoss+decay.*phaseLoss,-decay.*phaseSin);

    z=complex(cos(ph),phaseSin);
    d0=complex(phaseLoss,-phaseSin);

    b=complex(zeros(5,numel(ph)));
    b(1,:)=1./d0;

    fac=(-y0/M).^(1:4)./[1 2 6 24];
    efac=(-y0).^(1:4)./[1 2 6 24];

    for n=1:4
        num=efac(n)+z.*(fac(1:n)*b(n:-1:1,:));
        b(n+1,:)=num./d0;
    end
    lowerWeights=(1./expm1((s+(0:4))*step)).*(step*exp(s*log(y0)-gammaln(s)));

    scale=exp(-s*log(M));
    phaseFactor=exp(1i*M*ph);

    if numel(remain)>=2*size(W,1)
        scaledW=W.*scale.';

        mixed(:,remain)=((scaledW*weights)*den+(scaledW*lowerWeights)*b).*phaseFactor;

    else
        tails=(weights*den+lowerWeights*b).*scale.*phaseFactor;

        mixed(:,remain)=W*tails;
    end
    nodes=numel(t);
end
function z=hurwitzZeta(s,M)
    if isempty(s)
        z=[];
        return;
    end
    H=max(M,ceil(2*max(s))+16);
    k=M:H-1;

    z=sum(exp(-s*log(k)),2);
    b=[1/12 -1/720 1/30240 -1/1209600 1/47900160 -691/1307674368000 7/523069747200 -3617/10670622842880000 43867/5109094217170944000 -174611/802857662698291200000];

    v=H./(s-1)+.5;
    rising=s/H;

    for j=1:numel(b)
        if j>1
            rising=rising.*(s+2*j-3).*(s+2*j-2)/H^2;
        end
        v=v+b(j)*rising;
    end
    z=z+exp(-s*log(H)).*v;
end

function v=single_cos(p,K,N,g)
    m=p.m;
    a=p.ab(1);
    b=p.ab(2);
    L=b-a;
    u=(0:N-1).'*pi/L;
    c=log(K/m.S);

    amp=(1+p.lambda*u.^2).^(-p.q);
    w=amp.*cos(u*(p.loc-a));
    w(1)=w(1)/2;

    cs=cos(u*(c-a));
    disc=exp(-m.r*m.T);

    if g==3
        v=disc*2/L*(K/m.S^2).*(w.'*cs);
        return;
    end
    sn=sin(u*(c-a));
    alt=(-1).^(0:N-1).';
    den=1+u.^2;

    if g==2
        V=(exp(b)*alt-(K/m.S).*(cs+u.*sn))./den;

    else
        V=(m.S*exp(b)*alt-K.*cs)./den+K.*sn./(max(u,realmin).*den);

        V(1,:)=m.S*(exp(b)-exp(c))-K.*(b-c);
    end
    if g==4
        w=-p.ld*u.*amp.*sin(u*(p.loc-a))-2*p.q*p.lambda/m.sigma*u.^2.*(1+p.lambda*u.^2).^(-p.q-1).*cos(u*(p.loc-a));
    end
    v=disc*2/L*(w.'*V);
end
function v=single_tail(p,K,N,g)
    m=p.m;
    a=p.ab(1);
    b=p.ab(2);
    L=b-a;
    h=pi/L;
    c=log(K/m.S);
    off=p.loc-c;
    off(K==m.S*exp(p.loc))=0;

    phase=[h*(p.loc+c-2*a),h*off];
    if g==1||g==4
        phase=[phase h*(p.loc-a)+pi];
    end
    orders=[2 1 0 1];
    s=2*p.q+orders(g);
    t=text_tail(s,N,phase,.16,1);
    n=numel(K);

    plus=t(1:n);
    minus=t(n+1:2*n);
    base=exp(-m.r*m.T)*p.lambda^(-p.q)/L*h^(-s);

    switch g
        case 1
            v=base*(2*m.S*exp(b)*real(t(end))-K.*real(plus+minus));
        case 2
            v=-base*(K/m.S).*imag(plus-minus);
        case 3
            v=base*(K/m.S^2).*real(plus+minus);
            v(off==0&2*p.q<=1)=Inf;
        case 4
            v=-base*p.ld*(2*m.S*exp(b)*imag(t(end))-K.*imag(plus+minus));
    end
end

