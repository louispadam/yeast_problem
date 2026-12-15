function [return_time, return_data] = ...
         cont_sudospec_etd_rk4(initial,parameters)
%CONT_SUDOSPEC_ETD_RK4 A scheme for simulation of the Vlasov-McKean
%  mean-field model for yeast metabolism based on pseudospectral spatial
%  discretization and 4th-order Runge-Kutta time-stepping with exponential
%  time differencing. This was intended as an improvement on the euler
%  time-stepping of CONT_SUDOSPEC_ETD_FEULER, but this approach to temporal
%  discretization was dropped in favor of proof-based schemes such as
%  CONT_CONS_LAG.
%
%  WARNING: This function is *UNFINISHED*. As noted in the introduction, it
%  was supplanted by CONT_PROOF and later CONT_CONS_LAG.
%
%  REQUIRED INPUTS:
%    initial     - Initial data
%    parameters  - System parameters
%
%    WARNING: Initial conditions are automatically interpreted as density
%    values across a uniform spatial mesh.
%
%  OUTPUTS:
%    return_time   - Time vector
%    return_data   - Simulation results [time x data]
%
%    WARNING: In accordance with the input, return_data is interpreted as
%    density values across a uniform spatial mesh.
%
%  Last updated 07/06/26 by Adam Petrucci
%
%  See also CONT_SUDOSPEC_ETD_FEULER, CONT_CONS_LAG, CONT_PROOF
%
arguments (Input)
    initial (1,:)       % initial conditions
    parameters struct   % parameters for simulation
end
arguments (Output)
    return_time (1,:)
    return_data (:,:)
end

    % Collect Inputs
    ic = initial;
    params = parameters;

    %****************************
    % System Parameters
    %****************************
    L=2*pi;
    a0=params.s1*2*L-L;
    a1=params.s2*2*L-L;
    b0=params.r1*2*L-L;
    b1=params.r2*2*L-L;
    c0=(params.r2+0.2*(1-params.r2))*2*L-L;
    c1=(params.r2+0.8*(1-params.r2))*2*L-L;
    del=params.del;     % for defining characteristic function via tanh
    eps=params.eps;     % diffusion coefficient
    alpha=params.alph;  % term in linear influence
    ct=params.ct;
    msz=params.m_sz;

    fprintf("epsilon is %d\n",parameters.eps);

    %******************************
    % Set up Fourier Transform
    %******************************
    N=length(ic); Nh=N/2;     % number of points
    dx=2*L/N;                % distance between points
    X=-L+(0:N-1)*dx; X=X.';  % vector of point positions
    kvec=fftshift(-Nh:Nh-1); kvec=kvec.'; % correction vector of positions to
                                      % match MatLab Fourier convention
    kx=kvec/2;               % ???
    kx = kx.';

    %****************************
    % Define characteristic functions
    %***************************
    dd2 = del/2; % so that tanh makes jump in approx length del
    
    c_ChiR = ct(b0,b1);
    ChiR = c_ChiR(X);
    ChiR = ChiR.';

    c_ChiS = ct(a0,a1);
    ChiS = c_ChiS(X);
    ChiS = ChiS.';

    %c_ChiP = ct(c0,c1);
    %ChiP = c_ChiP(X);
    %ChiP = ChiP.';

    %***************************************************
    % Start Iterations
    %**************************************************
    h=params.dt;
    t_final = params.tfin;
    %Symb=1+h*(eps^2*kx.^2*8*pi^2+1i*kx*4*pi);
    %squash=kx.^2<(max(kx.^2)/4);
    U=ic;
    Uf = fft(U);
    tt=0;

    steps = round(t_final/h + 1);
    sz = steps;
    keep = 1;
    if sz > msz
        sz = msz;
        keep = steps/msz;
    end
    time = zeros([1,sz]);
    data = zeros([sz,length(ic)]);
    data(1,:) = ic;
    
    k = 2;
    here = round(keep*k);
    for step = 2:steps
        %Uh=fft(U);
        %URh=fft(U.*ChiR);
        %PS=trapz(X,ChiS.*U)/2/L;   % interaction term (but normalized???)
        %Uh=(Uh+4*pi*h*1i*alpha*kx.*(URh*PS))./Symb;
        %Uh=Uh.*squash;    % ???
        %U=real(ifft(Uh));
        %U=U-(U<0).*(ChiP.*U); % restore U to positive in this region

        l_tm1 = exp(1i*kx*h/2).*Uf;
        nl_tm1 = alpha*trapz(ChiS,real(ifft(Uf)))*(1-exp(1i*kx*h/2)).*...
                 conv(fft(ChiR),Uf);
        Uf1 = l_tm1 + nl_tm1;

        l_tm2 = exp(1i*kx*h/2).*Uf;
        nl_tm2 = alpha*trapz(ChiS,real(ifft(Uf1)))*(1-exp(1i*kx*h/2)).*...
                 conv(fft(ChiR),Uf1);
        Uf2 = l_tm2 + nl_tm2;

        l_tm3 = exp(1i*kx*h/2).*Uf1;
        nl_tm3 = 2*alpha*trapz(ChiS,real(ifft(Uf2)))*...
                               (1-exp(1i*kx*h/2)).*...
                 conv(fft(ChiR),Uf2) - ...
                 alpha*trapz(ChiS,real(ifft(Uf)))*(1-exp(1i*kx*h/2)).*...
                 conv(fft(ChiR),Uf);
        Uf3 = l_tm3 + nl_tm3;

        l_tm = exp(1i*kx*h).*Uf1;
        nl_tm = -((-4-h*1i*kx+exp(1i*kx*h).*(4-3*h*1i*kx-h^2*kx.^kx)) + ...
                (2+h*1i*kx+exp(1i*kx*h).*(-2+h*1i*kx)) + ...
                (-4-3*h*1i*kx+h^2*k.^2+exp(h*1i*kx).*(4+h*1i*k))) / ...
                h^2.*k.^2;

        tt=tt+h;

        if step == here
            time(k) = tt;
            data(k,:) = U;
            k = k+1;
            here = round(keep*k);
            fprintf('Done step %d of %d.\n',step,steps)
        end

        %time(step) = tt;
        %data(step,:) = U;

    end

    return_time = time;
    return_data = data;
end