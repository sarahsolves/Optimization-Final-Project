function mse_aprox = surrogateMSE(E, xL, xU, coef)
    z = 2 * (E(:)' - xL(:)') ./ (xU(:)' - xL(:)') - 1;

    termos = [1, z, z.^2, ...
              z(1)*z(2), z(1)*z(3), z(2)*z(3)];

    mse_aprox = exp(termos * coef);
end