%RUNME  Module V12: conditional exchangeability, small-maximum laws of the
%       profile walk, and the marked Poisson description of the top orders.
%
%   V12.1  v12_exchange       conditional exchangeability given L_t        (~5 s)
%   V12.2  v12_smallmax_walk  small-maximum laws in the walk model         (~1 min)
%   V12.3  v12_smallmax_seq   the same laws on real sequences              (~20 s)
%   V12.4  v12_markedpoisson  marked Poisson counts at the top orders      (~20 s)
%   V12.5  v12_matchlength    match-length law and empty exact-length bins (~40 s)
%
%   Toolbox-free, GNU Octave compatible.  Runtime: about two minutes.

% Make the shared routines in ../common visible, whichever
% directory this script is launched from.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
clear all; more off;

fprintf('==================================================================\n');
fprintf(' Module V12 -- exchangeability, small maxima, marked Poisson counts\n');
fprintf('==================================================================\n\n');
fprintf('[V12.1] Conditional exchangeability given the match horizon\n');
v12_exchange();
fprintf('\n[V12.2] Small-maximum laws in the walk model\n');
v12_smallmax_walk([10 40 160 640], 2e5);
fprintf('\n[V12.3] Small-maximum laws on real sequences\n');
v12_smallmax_seq();
fprintf('\n[V12.4] Marked Poisson description of the top orders\n');
v12_markedpoisson();
fprintf('\n[V12.5] Match-length law and empty exact-length bins\n');
v12_matchlength();
