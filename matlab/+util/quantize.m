function q = quantize(v, delta, range)
%QUANTIZE  Uniform mid-tread quantizer of resolution delta (componentwise).
%   q = delta * round(v / delta), with a no-saturation check against the
%   declared symmetric range [-range, range] (range per component). The
%   project guarantees transmitted quantities lie in their declared ranges
%   (THEORY.md N4), so clamping should never trigger; if it does we warn,
%   since that signals a declared-range bug rather than normal operation.
q = delta * round(v ./ delta);
if nargin >= 3
    over = abs(q) > range + 1e-9;
    if any(over(:))
        warning('quantize:saturation', ...
            'quantizer saturated (%d comps); declared range too small.', nnz(over));
        q = max(min(q, range), -range);
    end
end
end
