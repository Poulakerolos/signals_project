function H = sos_response(sos, f, Fa)
% SOS_RESPONSE  Frequency response of a cascade of second-order sections.
%   sos : L x 6 matrix [b0 b1 b2 1 a1 a2],  f : frequencies in Hz,  Fa : sampling rate
    z1 = exp(-1j*2*pi*f(:)/Fa);              % z^-1 on the unit circle
    z2 = z1.^2;
    H  = ones(size(z1));
    for i = 1:size(sos, 1)
        H = H .* (sos(i,1) + sos(i,2)*z1 + sos(i,3)*z2) ./ (sos(i,4) + sos(i,5)*z1 + sos(i,6)*z2);
    end
end