function [x, fx, neval, trajeto] = newton_golden(f, gradf, hessf, x0, epsilon, itermax, tolAlpha)
% MÉTODO DE NEWTON
% COM BUSCA UNIDIMENSIONAL POR SEÇÃO ÁUREA
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%

    x = x0(:);
    fx = f(x);
    neval = 1;
    
    g = gradf(x);
    trajetogradf = g.';
    
    k = 0;
    
% Guarda os pontos para o gráfico.
    trajeto = x.';
    ftrajeto = fx.';

    while norm(gradf(x)) > epsilon && k < itermax
        k = k + 1;
        
        g = gradf(x);
        g = g(:);
        H = hessf(x);

        % Direcao de Newton: H*d = -g
        d = -H \ g;

        % Funcao unidimensional phi(alpha)
        phi = @(alpha) f(x + alpha*d);

        % Busca de alpha no intervalo [0, b]
        [alpha, nBusca] = buscaNewton(phi, 0, 10000, tolAlpha);

        % Atualiza x
        x = x + alpha*d;
        
        fx = f(x);
        
        neval = neval + nBusca + 1;
        
        g = gradf(x);
        trajetogradf(end + 1, :) = g.';
        
        trajeto(end + 1, :) = x.';
        ftrajeto(end + 1, :) = fx.';
        
    end
    
    fprintf('\nTrajeto de fx \n');
    disp(ftrajeto);
    
    fprintf('\nTrajeto do gradiente \n');
    disp(trajetogradf);
    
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
            'Color', 'm', 'MarkerFaceColor', 'm', ...
            'LineWidth', 1.5, 'MarkerSize', 5);
         
        plot(trajeto(1,1), trajeto(1,2), 'ks', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 9);
        
        plot(x(1), x(2), 'bp', ...
            'MarkerFaceColor', 'b', 'MarkerSize', 12);

        xlabel('x_1');
        ylabel('x_2');
        title('Newton com Seção Áurea');
        legend('Curvas de nível', 'Evolução do mínimo', ...
               'Ponto inicial', 'Mínimo final');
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
        title('Newton com Seção Áurea para f(x_1, x_2, 0)');
        legend('Curvas de nível', 'Evolução do mínimo', ...
            'Ponto inicial', 'Ponto final', ...
            'Location', 'best');
        hold off;
    end

end

function [alpha, neval] = buscaNewton(phi, a, b, tolAlpha)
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