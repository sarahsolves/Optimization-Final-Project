% Função pra calcular gradiente da função pseudo-objetivo
function grad = gradienteNumerico(fun, x)
    x = x(:);
    grad = zeros(size(x));

    for i = 1:numel(x)
        passo = 1e-6 * max(1, abs(x(i)));
        e = zeros(size(x));
        e(i) = passo;

        grad(i) = (fun(x + e) - fun(x - e)) / (2 * passo);
    end
end