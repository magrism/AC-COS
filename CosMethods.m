classdef CosMethods
    %COSMETHODS COS and AC-COS for European calls under symmetric VG.
    % model = struct('S',spot,'r',rate,'T',maturity,'sigma',sigma,'nu',nu).
    % K is a strike vector; interval = [a,b] is fixed when differentiating.
    % Each result is a 4-by-numel(K) matrix: price, Delta, Gamma, sigma-Vega.
    % Vega includes the derivative of the risk-neutral drift.
    %
    %   value = CosMethods.COS(model,K,N,interval);
    %   value = CosMethods.ACCOS(model,K,N,interval,order);
    % order=1 uses the leading correction; order=2 adds the next term.
    % Both methods retain exactly N finite COS terms. No toolbox is needed.
    % Corrections are asymptotic: small N can increase the error. They do not
    % remove interval error. Corrected Gamma is Inf at the center if q<=1/2.

    methods (Static)
        function value = COS(model,K,N,interval)
            p = prepare(model,K,N,interval);
            value = finiteSum(p,K(:).',N);
        end

        function value = ACCOS(model,K,N,interval,order)
            if nargin < 5, order = 1; end
            assert(ismember(order,[1 2]),'Correction order must be 1 or 2.');
            p = prepare(model,K,N,interval);
            K = K(:).';
            [leading,second] = corrections(p,K,N,false);
            value = finiteSum(p,K,N) + leading;
            if order == 2, value = value + second; end
        end

        function [leading,second] = correction(model,K,N,interval,mesh)
            % Separate corrections, also used to check quadrature refinement.
            p = prepare(model,K,N,interval);
            if nargin >= 5
                assert(isscalar(mesh) && mesh>0 && isfinite(mesh));
                p.mesh = mesh;
            end
            [leading,second] = corrections(p,K(:).',N,false);
        end

        function errors = integerErrors(model,K,interval,reference,maxN)
            % Maximum absolute errors at EVERY integer N=2,...,maxN.
            % errors(N,output,method), methods: COS, leading, two-term.
            % Work backwards using R_N = term_N + R_(N+1), avoiding a
            % special-function evaluation at every integer. No saved cache.
            p = prepare(model,K,maxN,interval);
            K = K(:).';
            assert(isequal(size(reference),[4 numel(K)]));
            values = zeros(4,numel(K),maxN);
            total = zeros(4,numel(K));
            compensation = total;
            for N = 1:maxN
                increment = cosBlock(p,K,N-1,N-1);
                adjusted = increment - compensation;
                next = total + adjusted;
                compensation = (next-total) - adjusted;
                total = next;
                values(:,:,N) = total;
            end
            [leading,second] = corrections(p,K,maxN+1,false);
            errors = NaN(maxN,4,3);
            for N = maxN:-1:2
                [firstTerm,secondTerm] = corrections(p,K,N,true);
                leading = leading + firstTerm;
                second = second + secondTerm;
                base = values(:,:,N);
                errors(N,:,1) = max(abs(base-reference),[],2).';
                errors(N,:,2) = max(abs(base+leading-reference),[],2).';
                errors(N,:,3) = max(abs(base+leading+second-reference),[],2).';
            end
        end

        function bounds = priceBounds(model,K,N,interval)
            % Strike-specific spectral price bounds [COS, leading AC-COS].
            % These do not bound Greek errors or the two-term correction.
            p = prepare(model,K,N,interval);
            assert(N>=2,'The price bounds require N >= 2.');
            K = K(:).';
            L = diff(interval); ell = L/pi;
            alpha = (p.location-interval(1))/L;
            offset = (log(K/model.S)-p.location)/L;
            phase = [repmat(alpha+1,size(K)); 2*alpha+offset; -offset];
            weights = [repmat(model.S*exp(interval(2)),size(K)); K/2; K/2];
            sine = K*ell/2 .* (phaseBound(2*p.q+3,phase(2,:),N,true) ...
                + phaseBound(2*p.q+3,offset,N,true));
            original = sum(weights.*phaseBound(2*p.q+2,phase,N,false),1);
            remainder = sum(weights.*phaseBound(2*p.q+4,phase,N,false),1);
            scale = 2*exp(-model.r*model.T)*p.lambda^(-p.q)/L*ell^(2*p.q+2);
            bounds = scale*[original+sine; (1+p.q/p.lambda)*ell^2*remainder+sine].';
        end
    end
end

function p = prepare(m,K,N,ab)
for field = {'S','r','T','sigma','nu'}
    assert(isfield(m,field{1}),'Missing model field: %s',field{1});
    validateattributes(m.(field{1}),{'numeric'},{'real','finite','scalar'});
end
assert(m.S>0 && m.T>0 && m.sigma>0 && m.nu>0);
validateattributes(N,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(K,{'numeric'},{'vector','real','finite','positive','nonempty'});
validateattributes(ab,{'numeric'},{'vector','real','finite','numel',2});
lambda = m.sigma^2*m.nu/2;
assert(lambda<1,'The exponential moment requires sigma^2*nu/2 < 1.');
location = (m.r+log1p(-lambda)/m.nu)*m.T;
c = log(K/m.S);
assert(ab(1)<min(c) && ab(2)>max(c),'All strikes must be inside [a,b].');
assert(ab(1)<location && ab(2)>location,'The density center must be inside [a,b].');
p = struct('model',m,'lambda',lambda,'q',m.T/m.nu, ...
    'location',location,'locationVega',-m.T*m.sigma/(1-lambda), ...
    'interval',ab,'mesh',0.16);
end

function value = finiteSum(p,K,N)
value = zeros(4,numel(K));
compensation = value;
for first = 0:8192:N-1
    increment = cosBlock(p,K,first,min(first+8191,N-1));
    adjusted = increment-compensation;
    next = value+adjusted;
    compensation = (next-value)-adjusted;
    value = next;
end
end

function value = cosBlock(p,K,first,last)
m = p.model; a = p.interval(1); b = p.interval(2); L = b-a;
c = log(K/m.S); k = (first:last).'; u = k*pi/L;
cs = cos(u*(c-a)); sn = sin(u*(c-a));
amplitude = (1+p.lambda*u.^2).^(-p.q);
w = amplitude.*cos(u*(p.location-a));
dw = -p.locationVega*u.*amplitude.*sin(u*(p.location-a)) ...
    - 2*p.q*p.lambda/m.sigma*u.^2.*(1+p.lambda*u.^2).^(-p.q-1).*cos(u*(p.location-a));
endpoint = (-1).^k; denominator = 1+u.^2;
payoff = (m.S*exp(b)*endpoint-K.*cs)./denominator ...
    + K.*sn./(max(u,realmin).*denominator);
delta = (exp(b)*endpoint-(K/m.S).*(cs+u.*sn))./denominator;
if first == 0
    w(1) = w(1)/2;
    payoff(1,:) = m.S*(exp(b)-exp(c))-K.*(b-c);
end
value = exp(-m.r*m.T)*2/L * ...
    [w.'*payoff; w.'*delta; (K/m.S^2).*(w.'*cs); dw.'*payoff];
end

function [leading,second] = corrections(p,K,N,singleTerm)
m = p.model; a = p.interval(1); b = p.interval(2); L = b-a; h = pi/L;
c = log(K/m.S); offset = p.location-c;
offset(K==m.S*exp(p.location)) = 0;
phases = [h*(p.location+c-2*a), h*offset, h*(p.location-a)+pi];
exponents = 2*p.q+(0:3);
if singleTerm
    tails = N.^(-exponents(:))*exp(1i*N*phases);
else
    tails = powerTails(exponents,N,phases,p.mesh);
end
n = numel(K);
plus = tails(:,1:n); minus = tails(:,n+1:2*n); endpoint = tails(:,end);
base = exp(-m.r*m.T)*p.lambda^(-p.q)/L;
price = base*h^(-2*p.q-2)*(2*m.S*exp(b)*real(endpoint(3))-K.*real(plus(3,:)+minus(3,:)));
delta = -base*(K/m.S)*h^(-2*p.q-1).*imag(plus(2,:)-minus(2,:));
gamma = base*(K/m.S^2)*h^(-2*p.q).*real(plus(1,:)+minus(1,:));
vega = -base*p.locationVega*h^(-2*p.q-1) ...
    *(2*m.S*exp(b)*imag(endpoint(2))-K.*imag(plus(2,:)+minus(2,:)));
leading = [price;delta;gamma;vega];
second = [base*h^(-2*p.q-3)*K.*imag(plus(4,:)-minus(4,:)); ...
    base*h^(-2*p.q-2)*(2*exp(b)*real(endpoint(3))-(K/m.S).*real(plus(3,:)+minus(3,:))); ...
    -base*p.q/p.lambda*h^(-2*p.q-2)*(K/m.S^2).*real(plus(3,:)+minus(3,:)); ...
    base*h^(-2*p.q-2)*(-p.locationVega*K.*real(minus(3,:)-plus(3,:)) ...
    -(2*p.q/m.sigma)*(2*m.S*exp(b)*real(endpoint(3))-K.*real(plus(3,:)+minus(3,:))))];
% A finite value is inappropriate at the singularity when q <= 1/2.
singular = offset==0 & p.q<=0.5;
leading(3,singular) = Inf;
end

function tails = powerTails(s,N,phase,step)
% Complex tails sum_{k=N}^infinity exp(i*k*phase)/k^s.
% Logarithmic quadrature of their Laplace integral avoids direct tail sums.
% At zero phase use Euler--Maclaurin evaluation of the Hurwitz zeta.
s = s(:); phase = phase(:).';
wrap = abs(phase)>pi;
phase(wrap) = mod(phase(wrap)+pi,2*pi)-pi;
tails = complex(zeros(numel(s),numel(phase)));
zero = phase==0;
if any(zero)
    valid = s>1;
    tails(valid,zero) = repmat(hurwitzZeta(s(valid),N),1,nnz(zero));
    % The divergent Gamma case is handled explicitly in corrections().
end
remaining = find(~zero);
if isempty(remaining), return; end
ph = phase(remaining);
step = min([step,0.20,0.90/sqrt(max(s))]);
low = log(min(1,N*min(abs(ph)))*1e-4);
high = log(max(90,max(s)+16*sqrt(max(s))+50));
t = (floor(low/step):ceil(high/step))*step;
y = exp(t); y0 = y(1);
weights = zeros(numel(s),numel(t));
weights(1,:) = exp(s(1)*t-y-gammaln(s(1)))*step;
for j = 2:numel(s)
    weights(j,:) = weights(j-1,:).*y/(s(j)-1);
end
% Half-angle sine and expm1 preserve accuracy near zero phase.
phaseSin = sin(ph); phaseLoss = 2*sin(ph/2).^2;
decayLoss = -expm1(-y.'/N); decay = exp(-y.'/N);
denominator = 1./complex(decayLoss+decay.*phaseLoss,-decay.*phaseSin);
z = complex(cos(ph),phaseSin); d0 = complex(phaseLoss,-phaseSin);
coefficients = complex(zeros(5,numel(ph)));
coefficients(1,:) = 1./d0;
factor = (-y0/N).^(1:4)./[1 2 6 24];
expFactor = (-y0).^(1:4)./[1 2 6 24];
for j = 1:4
    numerator = expFactor(j)+z.*(factor(1:j)*coefficients(j:-1:1,:));
    coefficients(j+1,:) = numerator./d0;
end
lowerWeights = (1./expm1((s+(0:4))*step)) ...
    .* (step*exp(s*log(y0)-gammaln(s)));
tails(:,remaining) = (weights*denominator+lowerWeights*coefficients) ...
    .* exp(-s*log(N)).*exp(1i*N*ph);
end

function z = hurwitzZeta(s,N)
H = max(N,ceil(2*max(s))+16); k = N:H-1;
z = sum(exp(-s*log(k)),2);
bernoulli = [1/12 -1/720 1/30240 -1/1209600 1/47900160 ...
    -691/1307674368000 7/523069747200 -3617/10670622842880000 ...
    43867/5109094217170944000 -174611/802857662698291200000];
value = H./(s-1)+0.5; rising = s/H;
for j = 1:numel(bernoulli)
    if j>1, rising = rising.*(s+2*j-3).*(s+2*j-2)/H^2; end
    value = value+bernoulli(j)*rising;
end
z = z+exp(-s*log(H)).*value;
end

function value = phaseBound(s,phasePi,N,isSine)
absolute = N^(-s)+N^(1-s)/(s-1);
value = min(absolute,N^(-s)./abs(sinpi(phasePi/2)));
if isSine, value(phasePi==round(phasePi)) = 0; end
end
