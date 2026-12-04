function [Fs, Fc] = plos_filterMatrices(filter_sin, filter_cos, mask)
%plos_filterMatrices  Stack masked, unit-norm quadrature filters into
% matrices (nChan x nPix), channel order = column-major (iORI, iSF), i.e.
% the same order as e2D(:) for an nORI x nSF energy map.
% Normalization follows SX_sim04_computeEnergy.m.
[nORI, nSF] = size(filter_sin);
nPix = numel(mask);
Fs = zeros(nORI*nSF, nPix);
Fc = zeros(nORI*nSF, nPix);
for iSF = 1:nSF
    for iORI = 1:nORI
        k = sub2ind([nORI, nSF], iORI, iSF);
        fs = filter_sin{iORI, iSF} .* mask; fs = fs / sqrt(sum(fs(:).^2));
        fc = filter_cos{iORI, iSF} .* mask; fc = fc / sqrt(sum(fc(:).^2));
        Fs(k, :) = fs(:)';
        Fc(k, :) = fc(:)';
    end
end
end
