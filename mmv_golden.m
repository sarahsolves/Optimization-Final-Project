function [x, fx, neval, k, trajeto, ftrajeto] = mmv_golden(f, gradf, x0, theta, epsilon, tolAlpha, itermax)
% MMV - MÉTODO DA MÉTRICA VARIÁVEL
% COM BUSCA UNIDIMENSIONAL POR SEÇÃO ÁUREA
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%
% THETA = 0 DFP
% THETA = 1 BFGS

    x = x0(:);
    fx = f(x);
    
    g = gradf(x);
    g = g(:);
    historicog = g.';
    
    n = length(x);
    H = eye(n);
    
    neval = 1;
    k = 0;

 % Guarda os pontos para o gráfico.
    trajeto = x.'; 
    ftrajeto = fx.';

    for k = 1:itermax
        
        g = gradf(x);
        g = g(:);
        
        if norm(g) <= epsilon
            k = k - 1;
            break;
        end


        % Direção de busca
        d = -H * g;

        % Minimização unidimensional pela seção áurea
        phi = @(alpha) f(x + alpha * d);
        [alpha, nBusca] = buscaMMV(phi, 0, 40000, tolAlpha);
        neval = neval + nBusca;

        % Atualização do ponto
        x_novo = x + alpha * d;

        % Vetores de deslocamento e variação do gradiente
        p = x_novo - x;
        y = gradf(x_novo);
        historicog(end + 1, :) = y.';
        y = y(:) - g;

        sigma = p' * y;
        tau = y' * H * y;

        if sigma <= 1e-12 || abs(tau) <= 1e-12
            H = eye(n);  % reinicia a matriz de busca
            x = x_novo;
            fx = f(x);

            trajeto(end + 1, :) = x.';
            ftrajeto(end + 1, :) = fx.';
            neval = neval + 1;
            continue;
        end

        Hy = H * y;

        % Atualização da métrica
        D = ((sigma + theta*tau) / sigma^2) * (p * p') ...
          + ((theta - 1) / tau) * (Hy * Hy') ...
          - (theta / sigma) * (Hy * p' + p * Hy');

        H = H + D;
        x = x_novo;
        trajeto(end + 1, :) = x.';
        
        fx = f(x);
        ftrajeto(end + 1, :) = fx.';
        neval = neval + 1;

        if norm(gradf(x)) <= epsilon
            break;
        end
    end
    
    %%Imprimir resultado do gradiente.
    fprintf('\n Gradiente\n');

    disp(historicog);
    
    %% Gráfico para funções de duas variáveis.
    if numel(x0) == 2
        margem = 1;
        xmin = min(trajeto(:,1)) - margem;
        xmax = max(trajeto(:,1)) + margem;
        ymin = min(trajeto(:,2)) - margem;
        ymax = max(trajeto(:,2)) + margem;

        [X, Y] = meshgrid(linspace(xmin, xmax, 100), ...
                          linspace(ymin, ymax, 100));

        Z = zeros(size(X));
        for j = 1:numel(X)
            Z(j) = f([X(j); Y(j)]);
        end

        figure;
        contour(X, Y, Z, 30);
        hold on;
        plot(trajeto(:,1), trajeto(:,2), '-o', ...
             'Color', 'm', 'MarkerFaceColor', 'm', 'LineWidth', 1.5, 'MarkerSize', 5);
        
        plot(trajeto(1,1), trajeto(1,2), 'ks', ...
             'MarkerFaceColor', 'k', 'MarkerSize', 9);
        
         plot(x(1), x(2), 'bp', ...
             'MarkerFaceColor', 'b', 'MarkerSize', 12);

        xlabel('x_1');
        ylabel('x_2');
        title('MMV com Seção Áurea');
        legend('Curvas de nível', 'Evolução do mínimo', ...
               'Ponto inicial', 'Ponto final');
        grid on;
        axis equal;
        hold off;
    end
    
    %% Gráfico para funções de 3 variáveis
    if numel(x0) == 3
        margem = 15000;

        xmin = min(trajeto(:,1)) - margem;
        xmax = max(trajeto(:,1)) + margem;
        ymin = min(trajeto(:,2)) - margem;
        ymax = max(trajeto(:,2)) + margem;

        [X1, X2] = meshgrid(linspace(xmin, xmax, 100), ...
                    linspace(ymin, ymax, 100));

        x3_fixo = 0;
        Z = zeros(size(X1));

        for k = 1:numel(X1)
            Z(k) = f([X1(k); X2(k); x3_fixo]);
        end

        figure;
        contour(X1, X2, Z, 30);
        hold on;

        plot(trajeto(:,1), trajeto(:,2), '-o', ...
            'Color', 'm', 'MarkerFaceColor', 'm', ...
            'LineWidth', 1.5, 'MarkerSize', 5);

        plot(trajeto(1,1), trajeto(1,2), 'ks', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 9);

        plot(x(1), x(2), 'bp', ...
            'MarkerFaceColor', 'b', 'MarkerSize', 12);

        grid on;
        axis equal;
        xlabel('x_1');
        ylabel('x_2');
        title('MMV com Seção Áurea para f(x_1, x_2, 0)');
        legend('Curvas de nível', 'Evolução do mínimo', ...
            'Ponto inicial', 'Ponto final', ...
            'Location', 'best');
        hold off;
    end
end


function [alpha, neval] = buscaMMV(phi, a, b, tolAlpha)
% Busca o mínimo de phi no intervalo [a,b] pela seção áurea.

    r = (sqrt(5) - 1) / 2;

    x1 = b - r*(b - a);
    x2 = a + r*(b - a);

    f1 = phi(x1);
    f2 = phi(x2);
    neval = 2;

    while (b - a) > tolAlpha
        if f1 > f2
            a = x1;
            x1 = x2;
            f1 = f2;

            x2 = a + r*(b - a);
            f2 = phi(x2);
        else
            b = x2;
            x2 = x1;
            f2 = f1;

            x1 = b - r*(b - a);
            f1 = phi(x1);
        end

        neval = neval + 1;
    end

    alpha = (a + b) / 2;
end