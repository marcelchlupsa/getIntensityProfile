function indexed = referenceRings(quality,energy_keV,pitch)
% Cubic assignments for this series. The first search band is unassigned.
hkl = ["other" "111" "110" "200" "200" "220" "211" "311" "222" ...
    "220" "310" "420" "321" "422" "511/333"];
N = [0 3 2 4 4 8 6 11 12 8 10 20 14 24 27];
indexed = quality(quality.band>1,:);
bcc = ismember(indexed.band,[3 5 7 10 11 13]);
indexed.phase = repmat("FCC",height(indexed),1);
indexed.phase(bcc) = "BCC";
indexed.hkl = hkl(indexed.band)';
indexed.sumSquares = N(indexed.band)';
indexed.referenceA_A = repmat(3.69,height(indexed),1);
indexed.referenceA_A(bcc) = 2.947;
lambda = 12.398419843320026/energy_keV;
theta = asin(lambda*sqrt(indexed.sumSquares)./(2*indexed.referenceA_A));
indexed.expectedTwoTheta_deg = rad2deg(2*theta);
indexed.pxPerMm = tan(2*theta)/pitch;
end
