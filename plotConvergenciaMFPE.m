function plotConvergenciaMFPE(historicos, nomes)
% historicos: cell array com um vetor de convergência por método
% nomes:      cell array com o nome de cada método

    nMetodos = numel(historicos);
    nIteracoes = max(cellfun(@numel, historicos));
    dados = NaN(nIteracoes, nMetodos);

    for m = 1:nMetodos
        h = historicos{m}(:);
        dados(1:numel(h), m) = h;
    end

    figure;
    plot(0:nIteracoes-1, dados, '-o', ...
       'Color', 'm', 'MarkerFaceColor', 'm', ...
       'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Iteração');
    ylabel('Melhor valor de f(x)');
    title('Convergência do método com MFPE');
    legend(nomes, 'Location', 'best');
    grid on;
end