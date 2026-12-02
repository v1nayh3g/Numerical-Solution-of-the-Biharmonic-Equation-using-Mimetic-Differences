function setup_mole()
%SETUP_MOLE  Add the MOLE library's MATLAB/Octave sources to the path.
%
%   Looks for MOLE in this order:
%     1. the MOLE_PATH environment variable (root of a MOLE checkout)
%     2. external/mole   (git submodule shipped with this repo)
%     3. mole/           (a copy placed next to this file)
%
%   Handles both the current layout (src/octave) and the older one
%   (src/matlab_octave).

    if exist('lap2D', 'file') == 2 && exist('robinBC2D', 'file') == 2
        return;   % already on the path
    end

    here  = fileparts(mfilename('fullpath'));
    roots = {getenv('MOLE_PATH'), ...
             fullfile(here, 'external', 'mole'), ...
             fullfile(here, 'mole')};
    subdirs = {fullfile('src', 'octave'), fullfile('src', 'matlab_octave')};

    for r = 1:numel(roots)
        if isempty(roots{r}), continue; end
        for s = 1:numel(subdirs)
            p = fullfile(roots{r}, subdirs{s});
            if exist(fullfile(p, 'lap2D.m'), 'file')
                addpath(p);
                return;
            end
        end
    end

    error('setup_mole:notFound', ...
         ['MOLE not found. Run "git submodule update --init" in this repo, ' ...
          'or set MOLE_PATH to the root of a MOLE checkout ' ...
          '(https://github.com/csrc-sdsu/mole).']);
end
