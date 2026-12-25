function c = config(varargin)
% Keep historical fixed-step results on the original continuous envelope.
    if isempty(varargin), name='matched'; else, name=varargin{1}; end
    c=pnnl39.config(name,'legacy');
end
