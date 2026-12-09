function Y = ieeglab_highpass(X, srate, cutoff, order)
% ieeglab_highpass() - Zero-phase Butterworth high-pass along the second
%       dimension, with no toolbox: the design of FieldTrip's default high-pass
%       filter (ft_preproc_highpassfilter, 'but', order 6, two-pass), built as
%       second-order sections so that it stays stable at low cutoffs. The edges
%       are handled differently (below): FieldTrip's filtfilt pads a few
%       samples, so on short epochs the two differ near the ends.
%
% Usage:
%   Y = ieeglab_highpass(X, srate, cutoff)
%   Y = ieeglab_highpass(X, srate, cutoff, order)
%
% X       data, filtered along dimension 2 (e.g. contacts x samples, or
%         contacts x samples x epochs: each row of each epoch on its own)
% srate   sampling rate (Hz)
% cutoff  -3 dB frequency of one pass (Hz); after the two passes the gain
%         there is -6 dB
% order   even filter order. Default 6, as FieldTrip.
%
% Each row is demeaned, padded at both ends with its mirror image (up to
% three periods of the cutoff, at most the row's length minus one), filtered
% forward and backward, each pass starting in the steady state of its first
% sample (as filtfilt), and cropped. Non-finite samples are set to zero for
% the filtering and returned as NaN. Used by ieeglab_icaref to fit ICA on a
% high-passed copy of the data, as Michelmann et al. (2018).
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 4 || isempty(order), order = 6; end
if ~(isscalar(cutoff) && cutoff > 0 && cutoff < srate / 2)
    error('ieeglab_highpass:cutoff', 'The cutoff must be between 0 and the Nyquist frequency (%g Hz).', srate / 2);
end
if mod(order, 2) || order < 2
    error('ieeglab_highpass:order', 'The order must be even and at least 2.');
end
% ---- second-order sections: analog prototype pole pairs, high-pass transform,
% bilinear transform with the cutoff prewarped; each section s^2 / (s^2 + 2 z W s + W^2)
W = tan(pi * cutoff / srate);
nSec = order / 2;
B = repmat([1 -2 1], nSec, 1); A = zeros(nSec, 3);
for k = 1:nSec
    z = sin(pi * (2 * k - 1) / (2 * order));               % damping of the k-th pole pair
    a = [1 + 2 * z * W + W^2, 2 * W^2 - 2, 1 - 2 * z * W + W^2];
    A(k, :) = a / a(1); B(k, :) = B(k, :) / a(1);
end

% ---- data: double, demeaned, non-finite samples zeroed
sz = size(X); n = sz(2);
Y = double(reshape(X, sz(1), n, []));      % any further dimensions as epochs
bad = ~isfinite(Y);
Y(bad) = 0;
cnt = max(sum(~bad, 2), 1);
Y = Y - sum(Y, 2) ./ cnt;
Y(bad) = 0;
if n < 2, Y(bad) = NaN; return; end

% ---- mirror padding at both ends, forward and backward pass, crop
np = min(n - 1, ceil(3 * srate / cutoff));
lead = Y(:, np + 1:-1:2, :);       % mirror: an odd reflection (filtfilt's) of noisy data
tail = Y(:, n - 1:-1:n - np, :);   % shifts the padding by 2 x(1), a step the filter passes
Y = cat(2, lead, Y, tail);
% Each pass starts in the steady state of its first sample, as filtfilt: a
% high-pass has no output for a constant, so filtering x - x(1) from rest is the
% same, and no start-up transient reaches the data
Y = Y - Y(:, 1, :);
for k = 1:nSec, Y = filter(B(k, :), A(k, :), Y, [], 2); end
Y = flip(Y, 2);
Y = Y - Y(:, 1, :);
for k = 1:nSec, Y = filter(B(k, :), A(k, :), Y, [], 2); end
Y = flip(Y, 2);
Y = Y(:, np + 1:np + n, :);
Y = reshape(Y, sz);
Y(bad) = NaN;
end
