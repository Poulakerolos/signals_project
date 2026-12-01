function play_safe(y, fs)
    pk = max(abs(y));
    if pk > 1
        y = y / pk;
    end
    sound(y, fs);
    pause(length(y)/fs + 0.3);
end
