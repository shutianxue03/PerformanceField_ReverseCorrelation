function e3D = plos_energy(patches, Fs, Fc, nORI, nSF)
%plos_energy  Energies for a cell array of patches -> nTrials x nORI x nSF.
n = numel(patches);
e3D = zeros(n, nORI, nSF);
for t = 1:n
    e3D(t, :, :) = reshape(plos_energyFlat(patches{t}, Fs, Fc), nORI, nSF);
end
end
