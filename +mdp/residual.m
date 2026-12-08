function F = residual(t,z,zdot,a)
%RESIDUAL Return device descriptor residuals followed by real/imaginary KCL.
    F=a.M*zdot-mdp.equations(t,z,a);
end
