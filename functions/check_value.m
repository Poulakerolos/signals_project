function check_value(name, got, expected)
% CHECK_VALUE  Prints PASS or FAIL when comparing a result with its expected value.
%   Used by the test scripts in tests/.

    ok = numel(got) == numel(expected) && max(abs(got(:) - expected(:))) < 1e-4;
    if ok
        fprintf('PASS  %s\n', name);
    else
        fprintf('FAIL  %s\n', name);
        disp('  got:');      disp(got(:)');
        disp('  expected:'); disp(expected(:)');
    end
end
