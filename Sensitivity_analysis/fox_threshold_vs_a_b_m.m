function results = fox_threshold_vs_a_b_m(mode)
% FOX_THRESHOLD_VS_A_B_M
% One-at-a-time sensitivity of the fox extinction threshold gamma* to
% a1, a2, b1, b2, m1 and m2 in the original model vivi.m.
%
% Three separate EPS figures, each with two vertically stacked panels:
%   a1/a2, b1/b2, m1/m2 (no legends or axis titles).
%
% Commands:
%   results = fox_threshold_vs_a_b_m();        % compute or resume
%   results = fox_threshold_vs_a_b_m('plot');  % plot cached results only
%   results = fox_threshold_vs_a_b_m('reset'); % delete cache and recompute
%
% IMPORTANT: Zero in a plot means the fox was extinct for all gamma values;
% the original numeric result remains NaN. Other NaN values are left missing.

if nargin < 1, mode = 'compute'; end
mode = lower(char(mode));
assert(any(strcmp(mode,{'compute','plot','reset'})), ...
    'Mode must be compute, plot or reset.');
folder = fileparts(mfilename('fullpath'));
addpath(folder);
cacheFile = fullfile(folder,'fox_threshold_a_b_m_results.mat');

% Parameter ordering must match vivi.m.
r1=0.3; K1=1000; a1=0.01; b1=0.02; alpha1=0.01;
r2=0.5; K2=1000; a2=0.025; b2=0.02; alpha2=0.01;
p1=0.03; p2=0.03; c1=0.05; m1=0.15;
q1=0.05; q2=0.05; c2=0.15; m2=0.15;
s1=0.1; s2=0.1; m3=0.15;
Pbase = [r1 K1 a1 b1 alpha1 r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3 0];

% Exploration intervals from the appendix (rounded for attack rates).
% Include baseline values exactly (e.g. a2 = 0.025).
a_values = unique([linspace(0,0.03,21),a1,a2]);
b_values = unique([linspace(0,0.04,21),b1,b2]);
m_values = unique([linspace(0.10,0.20,21),m1,m2]);

names       = {'a1','a2','b1','b2','m1','m2'};
paramIdx    = [3,8,4,9,14,18];
baselines   = [a1,a2,b1,b2,m1,m2];
grids       = {a_values,a_values,b_values,b_values,m_values,m_values};

% Extinction criterion; matches earlier analyses.
gamma_values = linspace(0,1,201);
gamma_tol   = 1e-5;
fox_tol     = 1e-6;
x0          = [1000 1000 3 20 0.2];
T           = 50000;
tspan       = [0 linspace(0.9*T,T,101)];
opts = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

settings = struct('Pbase',Pbase,'names',{names},'paramIdx',paramIdx, ...
    'grids',{grids},'gamma_values',gamma_values, ...
    'gamma_tol',gamma_tol,'fox_tol',fox_tol,'x0',x0,'tspan',tspan);

if strcmp(mode,'reset') && exist(cacheFile,'file')==2
    delete(cacheFile);
end

if exist(cacheFile,'file')==2
    S = load(cacheFile);
    if ~isfield(S,'settings') || ~isequaln(S.settings,settings)
        if strcmp(mode,'plot')
            error('Saved results were computed with different settings. Run reset.');
        else
            fprintf('Cached settings differ. Starting new calculations.\n');
            results=struct();
        end
    else
        results=S.results;
        fprintf('Loaded saved results from %s\n',cacheFile);
    end
else
    if strcmp(mode,'plot')
        error('No cached results found. Run fox_threshold_vs_a_b_m() first.');
    end
    results=struct();
end

if ~strcmp(mode,'plot')
    assert(exist('vivi','file')==2,'vivi.m must be in the same folder.');
    for z = 1:numel(names)
        name=names{z};
        vals=grids{z}(:);
        n=numel(vals);

        if ~isfield(results,name) || height(results.(name))~=n || ...
                ~isequal(results.(name).(name),vals)
            gKeep=nan(n,1); gExt=nan(n,1);
            nTransitions=nan(n,1); status=repmat({'Pending'},n,1);
            results.(name)=table(vals,gKeep,gExt,nTransitions,status, ...
                'VariableNames',{name,'gamma_persistence', ...
                  'gamma_extinction','n_transitions','status'});
        end

        fprintf('\n=== %s: %d values ===\n',name,n);
        for k=1:n
            if ~strcmp(results.(name).status{k},'Pending')
                continue;  % resume completed points
            end
            P=Pbase;
            P(paramIdx(z))=vals(k);
            fprintf('%s = %.5g (%d/%d)\n',name,vals(k),k,n);
            extinct=false(size(gamma_values));
            for j=1:numel(gamma_values)
                extinct(j)=isFoxExtinct(gamma_values(j),P,tspan,x0,opts,fox_tol);
            end
            crossing=find(~extinct(1:end-1) & extinct(2:end));
            nTr=numel(crossing);
            lo=NaN; hi=NaN;
            if all(extinct)
                thisStatus='Extinct throughout the gamma range';
            elseif isempty(crossing)
                if any(extinct)
                    thisStatus='No persistence-to-extinction crossing detected';
                else
                    thisStatus='Persists throughout the gamma range';
                end
            else
                j=crossing(1);
                lo=gamma_values(j);
                hi=gamma_values(j+1);
                while hi-lo>gamma_tol
                    mid=(lo+hi)/2;
                    if isFoxExtinct(mid,P,tspan,x0,opts,fox_tol)
                        hi=mid;
                    else
                        lo=mid;
                    end
                end
                if extinct(1)
                    thisStatus='Crossing, but also extinct at gamma=0';
                elseif nTr>1
                    thisStatus='Multiple persistence-to-extinction crossings';
                else
                    thisStatus='Persistence-to-extinction crossing';
                end
            end
            results.(name).gamma_persistence(k)=lo;
            results.(name).gamma_extinction(k)=hi;
            results.(name).n_transitions(k)=nTr;
            results.(name).status{k}=thisStatus;
            save(cacheFile,'results','settings'); % saves every parameter point
        end
        disp(results.(name));
    end
end

% Create 3 figures with 2 vertical panels each.
for z=1:numel(names)
    assert(isfield(results,names{z}), 'Missing results for %s',names{z});
    assert(~any(strcmp(results.(names{z}).status,'Pending')), ...
        'Incomplete results for %s. Run compute first.',names{z});
end

pairs = {[1 2],[3 4],[5 6]};
fileNames = {'fox_threshold_vs_a1_a2.eps', ...
             'fox_threshold_vs_b1_b2.eps', ...
             'fox_threshold_vs_m1_m2.eps'};

for f=1:3
    fig=figure('Color','w','Units','centimeters', ...
        'Position',[2 2 19 25]);
    for panel=1:2
        z=pairs{f}(panel);
        nm=names{z};
        tbl=results.(nm);
        y=tbl.gamma_extinction;
        for k=1:numel(y)
            if isnan(y(k)) && strcmp(tbl.status{k}, ...
                    'Extinct throughout the gamma range')
                y(k)=0; % for plotting only; saved NaN is unchanged
            end
        end
        ax=subplot(2,1,panel);
        hold(ax,'on');
        plot(ax,tbl.(nm),y,'ko-','LineWidth',2, ...
             'MarkerSize',6,'MarkerFaceColor','k');
        xline(ax,baselines(z),'r--','LineWidth',1.5);
        xlim(ax,[min(grids{z}),max(grids{z})]);
        xlabel(ax,''); ylabel(ax,'');
        set(ax,'FontSize',30,'FontName','Arial','LineWidth',1.5);
        grid(ax,'on'); box(ax,'on');
        hold(ax,'off');
    end
    epsFile=fullfile(folder,fileNames{f});
    set(fig,'PaperPositionMode','auto');
    print(fig,epsFile,'-depsc','-painters');
    fprintf('Figure saved: %s\n',epsFile);
end
fprintf('Results saved: %s\n',cacheFile);
end

function extinct = isFoxExtinct(gamma,P,tspan,x0,opts,fox_tol)
P(22)=gamma;
[t,y]=ode45(@(t,y) vivi(t,y,P),tspan,x0,opts);
if t(end)<tspan(end) || any(~isfinite(y(:)))
    error('ODE integration failed at gamma=%.6g',gamma);
end
extinct = max(y(2:end,5)) < fox_tol;
end
