function [sys_unwarp] = unwarp_system_mat(sys, alpha, beta)
%UNWARP_SYSTEM use a mobius transformation to unwarp a system via 
% w -> -(beta w + beta)/(alpha w - alpha)


if nargin == 1
    alpha = 2;
    beta = -2;
end

[Aw, Bw, Cw, Dw] = ssdata(sys);
n = size(Aw);
I = eye(n);
am = inv(Aw - I);

% ad = alpha*A - beta*eye(n);
% ap = inv(alpha*A + beta*eye(n));



Aw = (-beta/alpha) * (Aw + I) * am;
B = (1/alpha) * (-am) * Bw;
C = -2 * beta * Cw * am;
D = Dw + alpha*C*B;

sys_unwarp = ss(A, B, C, D, 1);

end