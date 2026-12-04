function e = plos_energyFlat(patch, Fs, Fc)
%plos_energyFlat  Channel energies (1 x nChan) of one patch, identical to
% SX_sim04_computeEnergy.m: subtract the background luminance patch(1,1),
% project on masked unit-norm quadrature filters, energy = sqrt(s^2 + c^2).
p = patch(:) - patch(1,1);
e = sqrt((Fs*p).^2 + (Fc*p).^2)';
end
