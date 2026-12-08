function state = initialize(config)
% Share the case operating point with the descriptor and historical integrators.
    state = pnnl39.operatingPoint(config);
end
