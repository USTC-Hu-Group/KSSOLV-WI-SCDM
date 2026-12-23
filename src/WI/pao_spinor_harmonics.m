function [up, down] = pao_spinor_harmonics(real_harmonics, l, j)
%PAO_SPINOR_HARMONICS Couple one FR channel in the KSSOLV spin convention.
% Input is ylmr's degree-l block ordered as 0, 1c, 1s, 2c, 2s, ...
% ylmr's recurrence already includes the Condon-Shortley phase.
% Output columns are ordered by m_j from -j through j.

y = complex(zeros(size(real_harmonics)));
y(:, l+1) = real_harmonics(:, 1);
for m = 1:l
    positive = complex(real_harmonics(:, 2*m), real_harmonics(:, 2*m+1)) / sqrt(2);
    y(:, l+1+m) = positive;
    y(:, l+1-m) = (-1)^m * conj(positive);
end

mj = -j:j;
m_up = mj - 0.5;
m_down = mj + 0.5;
if j > l
    weight_up = sqrt((l + mj + 0.5) / (2*l + 1));
    weight_down = sqrt((l - mj + 0.5) / (2*l + 1));
else
    weight_up = sqrt((l - mj + 0.5) / (2*l + 1));
    weight_down = -sqrt((l + mj + 0.5) / (2*l + 1));
end
up = complex(zeros(size(y, 1), numel(mj)));
down = up;
valid_up = abs(m_up) <= l;
valid_down = abs(m_down) <= l;
up(:, valid_up) = y(:, l+1+m_up(valid_up)) .* weight_up(valid_up);
down(:, valid_down) = y(:, l+1+m_down(valid_down)) .* weight_down(valid_down);
end
