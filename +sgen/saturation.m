function se = saturation(E, A, B)
    if E > A
        se = B * ((E - A)^2) / E;
    else
        se = 0.0;
    end
end
