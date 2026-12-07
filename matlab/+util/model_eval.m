function [A, B] = model_eval(sys, i, theta)
%MODEL_EVAL  Local affine-in-parameter model of agent i at parameter theta.
%   A = A_ii(theta) = A0 + sum_k theta_k A_k,  B = B_i(theta) similarly.
theta = theta(:);
A = sys.A0{i};
B = sys.B0{i};
for k = 1:sys.q(i)
    A = A + theta(k) * sys.Ak{i}{k};
    B = B + theta(k) * sys.Bk{i}{k};
end
end
