function tf = contains(str, pattern, varargin)
  if any(strcmpi(varargin, 'IgnoreCase'))
    idx = find(strcmpi(varargin, 'IgnoreCase'));
    if idx < length(varargin) && varargin{idx+1}
      str = lower(str);
      pattern = lower(pattern);
    end
  end
  if iscell(str)
    tf = ~cellfun('isempty', strfind(str, pattern));
  elseif iscell(pattern)
    tf = false(size(str));
    for k = 1:numel(pattern)
      tf = tf | ~isempty(strfind(str, pattern{k}));
    end
  else
    tf = ~isempty(strfind(str, pattern));
  end
end
