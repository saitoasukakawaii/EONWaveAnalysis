function out = check_pwdb_windows(source, folder)
% Audit ambiguity of the five-beat upstroke windows in the PWDB release.
% Read the reference file only after the additional selections are fixed.
s = load(fullfile(source,'pwdb_data.mat'),'data');
w = s.data.waves;
fs = w.fs;
assert(fs == 500);
sites = struct('c','Carotid','b','Brachial','r','Radial','f','Femoral','a','AntTibial');
h = readtable(fullfile(folder,'history.csv'),'TextType','string');
assert(all(h.index == 0 | h.index == 1));
second = find(h.index == 1);
assert(all(h.index(second-1) == 0));
assert(all(h.path(second) == h.path(second-1) & h.subject(second) == h.subject(second-1)));
out = h(second,{'path','subject','boundary','tied_slope'});
out.choice = zeros(height(out),1);
out.independent_s = nan(height(out),1);
for i = 1:numel(second)
    row = second(i);
    key = char(out.path(i));
    id = out.subject(i);
    u = pwdb_history_pa(w.("P_"+sites.(key(1))){id});
    v = circshift(pwdb_history_pa(w.("P_"+sites.(key(2))){id}),h.shift(row));
    n = min(numel(u),numel(v));
    t = 0:1/fs:(5*n-1)*(1/fs);
    a = window(u(1:n),n,fs,t);
    b = window(v(1:n),n,fs,t);
    % The two slopes are in the last repeated pair. Their troughs
    % may be in the preceding beat, including on the downstream row.
    assert(abs(a.center-b.center) < .35*n);
    if b.trough <= a.trough
        au = foot(a,b.x);
        bv = foot(b,a.x);
    else
        au = foot(a,a.x);
        bv = foot(b,b.x);
    end
    cases = row-1:row;
    matched = h.up_rise(cases)==a.center & h.down_rise(cases)==b.center & ...
              h.up_min(cases)==a.trough & h.down_min(cases)==b.trough;
    assert(sum(matched)==1);
    choice = cases(matched);
    out.choice(i) = h.index(choice);
    out.independent_s(i) = abs(bv-au);
    assert(abs(out.independent_s(i)-h.archive_s(choice)) < 1e-10);
end
r = readtable(fullfile(folder,'records.csv'),'TextType','string');
base = h(h.index==0,:);
assert(isequal(base.path,r.path) && isequal(base.subject,r.subject));
pred = r.history_s;
idx = second-(1:numel(second))';
pred(idx) = out.independent_s;
out.difference_s = out.independent_s-r.published_s(idx);
writetable(out,fullfile(folder,'pwdb-window-cases.csv'));
e = abs(pred-r.published_s);
fprintf('Boundary and slope alternatives: %d and %d\n',sum(out.boundary),sum(out.tied_slope));
fprintf('Within 1 us: %d / %d. Maximum absolute difference: %.9g s\n',sum(e<=1e-6),height(r),max(e));
end

function a = window(p,n,fs,t)
q = p+p(1)-linspace(p(1),p(end),n);
[~,peak] = max(q);
x = repmat(q,1,5);
last = 4*n+peak;
indices = (last-ceil(n/2)):(last-1);
indices = indices(t(last)-t(indices) < (n/2)/fs);
[~,k] = min(x(indices));
slopes = zeros(size(indices));
intercepts = zeros(size(indices));
for j = 1:numel(indices)
    loc = indices(j)+(7:-1:-7);
    fit = polyfit(t(loc),x(loc),1);
    slopes(j) = fit(1);
    intercepts(j) = fit(2);
end
[~,j] = max(slopes);
a.x = x;
a.baseIndex = indices(k);
a.slope = slopes(j);
a.intercept = intercepts(j);
a.center = indices(j)-4*n-1;
a.trough = indices(k)-4*n-1;
end

function t = foot(mark,source)
base = mean(source(mark.baseIndex+(-1:1)));
t = (base-mark.intercept)/mark.slope;
end
