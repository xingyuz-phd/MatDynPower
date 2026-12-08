function [A, B] = saturationFit(E1, SE1, E2, SE2)
    if SE2 <= 0
        A = 1e9; B = 0.0;
        return;
    end
    if SE1 <= 0
        A = E1;
    else
        k = sqrt((E1 * SE1) / (E2 * SE2));
        A = (E1 - k * E2) / (1.0 - k);
    end
    B = (E2 * SE2) / ((E2 - A)^2);
end
