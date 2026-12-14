function [x, fx, neval, trajeto] = recozimento_simulado(f, x0, xmin, xmax, T0, alpha, Tmin)
% RECOZIMENTO SIMULADO
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%
%
% Entradas:
%   f     - funcao objetivo, chamada como f(x)
%   x0    - ponto inicial dentro do dominio
%   xmin  - vetor dos limites inferiores
%   xmax  - vetor dos limites superiores
%   T0    - temperatura inicial
%   alpha - fator de resfriamento, com 0 < alpha < 1
%   Tmin  - temperatura minima
%
% Saidas:
%   x     - solução final
%   fx    - valor de f nesse ponto

    tic; % Inicia a contagem do tempo

    x0 = x0(:);
    xmin = xmin(:);
    xmax = xmax(:);

    xAtual = x0;
    fAtual = f(xAtual);
    neval = 1;
    
    xMelhor = xAtual;
    fMelhor = fAtual;

    T = T0;
    n = numel(xAtual);
    
    iter = 0;
    trajeto = zeros(0, n + 6);
    
    while T > Tmin
        
        iter = iter + 1;
        temperatura = T;

        % Geração do vizinho
        perturbacao = rand(n,1) + rand(n,1) - rand(n,1) - rand(n,1);
        xNovo = xAtual + perturbacao * T;

        % Clamping (Projeção no limite mais próximo)
        xNovo = max(xmin, min(xmax, xNovo));

        fNovo = f(xNovo);
        deltaE = fNovo - fAtual;
        neval = neval + 1;

        % Critério de Metropolis
        aceitou = false;

        if deltaE < 0
            P = 1;
            aceitou = true;
        else
            P = exp(-deltaE / T);

            if rand < P
                aceitou = true;
            end
         
        end

        if aceitou
            xAtual = xNovo;
            fAtual = fNovo;
        end
        
        if fAtual < fMelhor
            xMelhor = xAtual;
            fMelhor = fAtual;
        end
        
        x = xAtual;
        fx = fAtual;
        
        trajeto(end + 1, :) = [iter, temperatura, ...
            xAtual(:)', fAtual, deltaE, P, aceitou];
    
        T = alpha * T;
    
    end
    
    % melhor valor
    
    x = xMelhor;
    fx = fMelhor;
    
    % tempo de execução

    tempo_execucao = toc;
    
    fprintf('Tempo de execução do SA: %.2f segundos\n', tempo_execucao);
    fprintf('Tempo de execução: %.2f minutos\n', tempo_execucao/60);
    
   %% Gráfico de convergência: melhor valor encontrado por iteração
   
   valoresAtuais = trajeto(:, n + 3);
   melhorPorIteracao = cummin([f(x0); valoresAtuais]);

   figure;
   plot(0:iter, melhorPorIteracao, '-o', ...
       'Color', 'm', 'MarkerFaceColor', 'm', ...
       'LineWidth', 1.5, 'MarkerSize', 4);
   xlabel('Iteração');
   ylabel('Melhor valor de f(x)');
   title('Convergência do Recozimento Simulado');
   legend('Melhor valor', 'Location', 'best');
   grid on;
    
end
