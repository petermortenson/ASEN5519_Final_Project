%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes and plots degree variance for given spherical harmonic
% coefficients at n degrees.
% Input:
%           n       : Degree vector [nm x 1]
%           C       : C coefficient vector [nm x 1]
%           S       : S coefficient vector [nm x 1]
%           figPath : Path to save figs; unsaved if empty (string)
% Output:
%           degVar  : Degree variance [n x 1]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function degVar = degreeVariance(n, C, S, figPath)
    arguments
        n               % Degree vector matching size of C and S
        C               % C coefficient vector
        S               % S coefficient vector
        figPath = []    % Location to save figure (unsaved if not provided)
    end

    % Condition inputs
    n = n(:);
    C = C(:);
    S = S(:);

    % Calculate degree variance
    degs = unique(n);
    degVar = zeros(numel(degs), 1);
    for d = 1:numel(degs)
        idx = (n == degs(d));
        degVar(d) = sum(C(idx).^2 + S(idx).^2);
    end

    % Plot variance by degree
    fig = figure();
    plot(degs, degVar, 'LineWidth',2);
    title('Linear Trend Degree Variance')
    xlabel('Degree');
    ylabel('Degree Variance');
    set(gca, 'YScale', 'log')
    grid()
    
    % Save figure if input figure path is valid
    if isa(figPath, 'char') || isa(figPath, 'string')
        exportgraphics(fig, fullfile(figPath, 'degreeVariance.png'), 'Resolution', 300);
    end

end