function y = pwdb_history_pa(mmhg)
% Invert the linear correction on the original PWDB beat. Re-export
% all samples before using a reconstructed history for a comparison.
p = reshape(mmhg,1,[])*133.33;
m = numel(p)-1;
d = round(m*(2*p(end)-p(1)-p(end-1)),2);
x = round(p-(0:m)*d/m,2);
endChange = x(1)-(x(end)+(x(end)-x(end-1)));
y = x+(0:m)*endChange/m;
assert(isequal(y/133.33,reshape(mmhg,1,[])));
end
