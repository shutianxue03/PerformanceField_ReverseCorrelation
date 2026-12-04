function [Nmul, Nadd, Nshared, crit] = plos_noiseParams(iB, p, critB1)
%plos_noiseParams  Map a fitted parameter vector of noise model B<iB> to
% [Nmul, Nadd, Nshared, criterion]; absent terms are 0.
% Layout per model as in Codes/fxn_NOM/fxn_predMetrics_v3.m:
%   B1 [Nmul Nadd Nshared crit]   B2 [Nadd Nshared crit]   B3 [Nmul Nshared crit]
%   B4 [Nmul Nadd crit]           B5 [Nmul crit]           B6 [Nadd crit]
%   B7 [Nshared crit]             B8 no internal noise; criterion = critB1
Nmul = 0; Nadd = 0; Nshared = 0;
switch iB
    case 1, Nmul = p(1); Nadd = p(2); Nshared = p(3); crit = p(4);
    case 2, Nadd = p(1); Nshared = p(2); crit = p(3);
    case 3, Nmul = p(1); Nshared = p(2); crit = p(3);
    case 4, Nmul = p(1); Nadd = p(2); crit = p(3);
    case 5, Nmul = p(1); crit = p(2);
    case 6, Nadd = p(1); crit = p(2);
    case 7, Nshared = p(1); crit = p(2);
    case 8, crit = critB1;
    otherwise, error('plos_noiseParams: unknown model B%d', iB);
end
end
