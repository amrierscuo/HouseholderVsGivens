%HouseHolderQR.m
function [Q, R] = HouseHolderQR(A)

    [m, n] = size(A);
    Q = eye(m);
    R = A;

    for i = 1:min(m, n)
        X = R(i:m, i);
        [Ht, ~] = HouseHolderMatrix(X);
        H = [eye(i-1) zeros(i-1, m-i+1); zeros(m-i+1, i-1) Ht];
        R = H * R;
        Q = Q * H;
    end
end

function [Ht, k] = HouseHolderMatrix(x)
    n = length(x);
    e1 = zeros(n, 1);
    e1(1) = 1;
    s = sign(x(1));
    if s == 0 % sign(0) vale 0 e la colonna non verrebbe azzerata
        s = 1;
    end
    k = s * norm(x);
    v = x + k * e1;
    if k == 0 % colonna di zeri: nessuna riflessione (0/0 darebbe NaN)
        Ht = eye(n);
    else
        Ht = eye(n) - 2 * (v * v') / (v' * v);
    end
end
