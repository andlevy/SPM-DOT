function [y,idx] = dot_getdata(Y,varargin)


idx = find(strcmpi(Y.(varargin{1}),varargin{2}));
y   = Y.y(:,idx);

