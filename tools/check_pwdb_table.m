function summary = check_pwdb_table(source, folder)
% Compare C++ replay with the original full-precision MATLAB table.
% Run validate_pwdb_replay.py first. No Signal Processing Toolbox needed.
s = load(fullfile(source,'pwdb_data.mat'),'data');
t = s.data.pw_inds;
r = readtable(fullfile(folder,'records.csv'),'TextType','string');
n = height(t);
assert(n == 4374 && isequal(double(t.subj_no),(1:n)'));
fields = ["ms","peak","p1in","p1pk","p2in","p2pk"];
labels = ["Pms","Psys","P1in","P1pk","P2in","P2pk"];
sites = unique(r.site,'stable');
assert(numel(sites) == 13 && height(r) == 13*n);
summary = table();
for i = 1:numel(sites)
    site = sites(i);
    a = r(r.site == site,:);
    assert(isequal(a.subject,(1:n)'));
    ap = t.(site+"_AP");
    ai = t.(site+"_AI");
    valid = isfinite(ap);
    assert(isequal(valid,isfinite(ai),isfinite(a.ap_mmhg),isfinite(a.aix_pct)));
    assert(isequal(valid,a.status == "resolved" | a.status == "archive_only"));
    for j = 1:numel(fields)
        when = t.(site+"_"+labels(j)+"_T")*s.data.waves.fs;
        assert(isequal(valid,isfinite(when)));
        assert(max(abs(when(valid)-round(when(valid)))) < 1e-9);
        assert(isequaln(round(when),a.(fields(j))));
    end
    err_ap = max(abs(ap(valid)-a.ap_mmhg(valid)));
    err_ai = max(abs(ai(valid)-a.aix_pct(valid)));
    cxx_ap = max(abs(ap(valid)-a.cxx_ap_mmhg(valid)));
    cxx_ai = max(abs(ai(valid)-a.cxx_aix_pct(valid)));
    assert(err_ap < 1e-10 && err_ai < 1e-10);
    assert(cxx_ap < 1e-10 && cxx_ai < 1e-10);
    summary = [summary; table(site,sum(valid),sum(~valid),err_ap,err_ai,cxx_ap,cxx_ai, ...
        'VariableNames',{'site','matched_six','absent','max_ap_mmhg','max_ai_pp', ...
                         'max_cxx_ap_mmhg','max_cxx_ai_pp'})]; %#ok<AGROW>
end
writetable(summary,fullfile(folder,'pwdb-replay-table.csv'));
end
