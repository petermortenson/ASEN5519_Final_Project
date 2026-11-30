function weights = calculateGaussianWeights(max_degree, smoothing_radius, earth_radius)

weights = zeros(max_degree, 1);

b = log(2)/(1-cos(smoothing_radius/earth_radius));

weights(1) = 1;
weights(2) = (1 + exp(-2*b))/(1 - exp(-2*b)) - 1/b;

for ii = 2:max_degree
    weights(ii+1) = -((2*(ii-1) + 1)/b)*weights(ii) + weights(ii-1);
end

end