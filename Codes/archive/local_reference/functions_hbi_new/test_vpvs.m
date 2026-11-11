vs_vals = [0.22; 0.42; 0.75; 1.60; 3.25; 3.50; 3.70; 3.90; 4.25; 4.50];
for i = 1:length(vs_vals)
    v = vs_vals(i);
    vp = 0.9409 + 2.0947*v - 0.8206*v^2 + 0.2683*v^3 - 0.0251*v^4;
    vp = max(vp, v * 1.5);
    ratio = vp / v;
    fprintf('Vs=%.2f  Vp=%.4f  Vp/Vs=%.2f', v, vp, ratio);
    if ratio > 6.0, fprintf('  ** EXCEEDS 6.0'); end
    fprintf('\n');
end
