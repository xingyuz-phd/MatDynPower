function m = mode()
% Relay memory is updated only at accepted network time levels.
    m = struct('name','online','time',0,'ibat0',0,'abnormalSince',NaN, ...
        'requestSince',NaN,'normalSince',NaN,'lastSchedule',0);
end
