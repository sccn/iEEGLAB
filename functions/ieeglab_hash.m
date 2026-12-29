function h = ieeglab_hash(s)
% ieeglab_hash() - Eight hexadecimal digits that stand for a text (FNV-1a, 32 bits).
%
% Usage:
%   h = ieeglab_hash('C:\data\sub-01\ieeg\sub-01_ieeg.vhdr')
%
% Tells two recordings apart without writing their folders in a shared file.
%
% Cedric Cannard, iEEGLAB, 2026

h = 2166136261;
for c = double(unicode2native(char(s), 'UTF-8'))
    a = double(bitxor(uint32(h), uint32(c)));
    h = mod(mod(a * 403, 2^32) + mod(a, 256) * 2^24, 2^32);     % a * 16777619, exact in double
end
h = lower(dec2hex(h, 8));
end
