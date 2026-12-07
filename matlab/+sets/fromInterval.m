function b = fromInterval(lo, hi)
%FROMINTERVAL Construct a sets.Box from elementwise lower/upper bounds.
lo = lo(:); hi = hi(:);
assert(all(hi >= lo - 1e-12), 'fromInterval: hi < lo');
b = sets.Box((hi + lo)/2, (hi - lo)/2);
end
