function summary = check_pwdb_tt(source, folder, ttDir, selection)
% Call the public TTAlgorithm files in ttDir, separately supplied.
% Run validate_pwdb_transit.py first. selection is "ambiguous", "all",
% or one of the PWDB path names. Predictions are made before scoring.
if nargin < 4, selection = "ambiguous"; end
selection = string(selection);
previous = path;
cleanup = onCleanup(@() path(previous));
addpath(ttDir);
assert(isfile(fullfile(ttDir,'TTAlgorithm.m')));
s = load(fullfile(source,'pwdb_data.mat'),'data');
w = s.data.waves;
assert(w.fs == 500);
sites = struct('c','Carotid','b','Brachial','r','Radial','f','Femoral','a','AntTibial');
h = readtable(fullfile(folder,'history.csv'),'TextType','string');
base = h(h.index == 0,:);
alternative = h(h.index == 1,:);
assert(height(base)+height(alternative)==height(h));
j = find(h.index==1);
assert(all(h.index(j-1)==0 & h.subject(j-1)==alternative.subject & h.path(j-1)==alternative.path));
other = base.archive_s;
other(j-(1:numel(j))') = alternative.archive_s;
ambiguous = false(height(base),1);
ambiguous(j-(1:numel(j))') = true;
if selection == "ambiguous"
    include = ambiguous;
elseif selection == "all"
    include = true(height(base),1);
else
    include = base.path == selection;
end
assert(any(include),'No such PWDB path');
paths = unique(base.path(include),'stable');
out = base(:,{'path','subject'});
out.tt_s = nan(height(base),1);
out.beats = nan(height(base),1);
out.spread_s = nan(height(base),1);
out.min_s = nan(height(base),1);
out.max_s = nan(height(base),1);
tic
for p = 1:numel(paths)
    key = char(paths(p));
    if strcmp(key,'a')
        first = 'AorticRoot';
        second = 'IliacBif';
    else
        first = sites.(key(1));
        second = sites.(key(2));
    end
    rows = find(include & base.path==paths(p));
    for i = rows'
        id = base.subject(i);
        x = pwdb_history_pa(w.("P_"+first){id});
        y = circshift(pwdb_history_pa(w.("P_"+second){id}),base.shift(i));
        n = min(numel(x),numel(y));
        X = [detrended(x(1:n)), detrended(y(1:n))];
        times = TTAlgorithm(repmat(X,5,1),500,1,1,1,0);
        assert(~isempty(times) && all(isfinite(times)));
        out.tt_s(i) = times(1);
        out.beats(i) = numel(times);
        out.spread_s(i) = max(times)-min(times);
        out.min_s(i) = min(times);
        out.max_s(i) = max(times);
    end
    fprintf('%s: %d pairs, %.3f s elapsed\n',key,numel(rows),toc);
    writetable(out(rows,:),fullfile(folder,"tt-"+paths(p)+"-"+selection+".csv"));
end
r = readtable(fullfile(folder,'records.csv'),'TextType','string');
assert(isequal(r.subject,base.subject) && isequal(r.path,base.path));
summary = table();
for key = [paths;"total"]'
    rows = include & (key=="total" | base.path==key);
    lag = out.tt_s(rows);
    diff = abs(lag-r.published_s(rows));
    nominal = abs(lag-base.archive_s(rows));
    candidates = min(nominal,abs(lag-other(rows)));
    row = table(key,sum(rows),sum(diff<=1e-6),max(diff),sum(nominal<=1e-6), ...
        max(nominal),sum(candidates<=1e-6),max(candidates),sum(out.spread_s(rows)>1e-6),max(out.spread_s(rows)), ...
        'VariableNames',{'site','n','within_us','max_published_s','periodic_within_us', ...
                         'max_periodic_s','covered','max_nearest_s','spread_over_us','max_spread_s'});
    summary = [summary;row]; %#ok<AGROW>
end
writetable(summary,fullfile(folder,"pwdb-transit-tt-"+selection+".csv"));
end

function v = detrended(x)
v = (x+x(1)-linspace(x(1),x(end),numel(x)))';
end
