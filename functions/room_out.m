function y = room_out(xc, h)
% ROOM_OUT  Fine-grid signal through the room (fast convolution), same length as the input.
    y = fftfilt(h, [xc(:); zeros(length(h)-1,1)]);
    y = y(1:length(xc));
end
