% Uso (desde la raiz del repositorio): OUT=tests/golden octave --no-gui -q tests/golden/generar_golden.m
% Extrae H, Q y H*Q de legacy/AcousticBeamforming.m (mismas lineas de calculo, sin la malla ni graficas)
c = 343; f = 1000; w = 2*pi*f; k = w/c;
N_r = 37; Radio = 3; Recs = (linspace(pi,0,N_r)).';
theta_beam = deg2rad(115); theta_dif = abs(Recs-theta_beam);
[theta_min,~] = find(theta_dif == min(theta_dif));
p_m = zeros(N_r,1); p_m(theta_min-1:1:theta_min+1) = 1;
[x_rec,y_rec,z_rec] = pol2cart(Recs,Radio,zeros(N_r,1));
N_f = 16; F_dx = 0.0215; M = zeros(N_f,3); L = N_f*F_dx;
M(1:N_f,1) = (((-L+F_dx)/2) : F_dx : (L/2));
H = zeros(N_r,N_f);
for i = 1:N_r
  r = sqrt((x_rec(i)-M(:,1)).^2 + (y_rec(i)-M(:,2)).^2 + (z_rec(i)-M(:,3)).^2);
  H(i,:) = exp(-1j*k*r)./(4*pi*r);
end
Q = pinv(H) * p_m; P = H*Q;
out = getenv('OUT');
fid = fopen([out '/legacy_abf_1khz_H.csv'],'w');
fprintf(fid,'# Octave 8.4, legacy/AcousticBeamforming.m (f=1000 Hz, 16 fuentes, dx=0.0215 m, 37 receptores R=3 m, haz 115 deg)\n# H[receptor,fuente] = exp(-jkr)/(4 pi r): fila por receptor, pares re,im por fuente\n');
for i=1:N_r, v=[real(H(i,:)); imag(H(i,:))]; fprintf(fid,'%.17g,',v(1:end-1)); fprintf(fid,'%.17g\n',v(end)); end; fclose(fid);
fid = fopen([out '/legacy_abf_1khz_QP.csv'],'w');
fprintf(fid,'# Octave 8.4, pinv(H)*p_m: Q (16 fuentes) y P = H*Q (37 receptores); p_m objetivo\n# kind,index,re,im\n');
for i=1:N_f, fprintf(fid,'Q,%d,%.17g,%.17g\n',i,real(Q(i)),imag(Q(i))); end
for i=1:N_r, fprintf(fid,'P,%d,%.17g,%.17g\n',i,real(P(i)),imag(P(i))); end
for i=1:N_r, fprintf(fid,'T,%d,%.17g,0\n',i,p_m(i)); end
fclose(fid);
printf('cond(H)=%g  rank=%d  ||Q||=%g\n', cond(H), rank(H), norm(Q));
