
function theta=theta_dndT_model(dndT,f,lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,C_probe,A_pump,xoffset)

r_pump = r_rms;
r_probe = r_rms;
kmax=1/sqrt(r_pump^2+r_probe^2)*2; % upper integral limit
q2=(1i)*2*pi*f*C_up/lambda_up;

% Compute probe beam deflection angle theta
% only considering dn/dT signal in the transparent material to measure
theta = zeros(length(f),1);
for n=1:1:length(f)
        theta(n,1)=integral(@(kvect) -C_probe*8*pi^2*kvect.^2.*(-besselj(1,2.*pi.*kvect.*xoffset)).*(-dndT./sqrt(4*pi^2*eta_up*kvect.^2+q2(n))).* ...
        BiFDTR_BO_TEMP(kvect,f(n),lambda_up,C_up,h_up,eta_up,lambda_down,C_down,h_down,eta_down,r_pump,r_probe,A_pump),0,kmax);
end
 
end
