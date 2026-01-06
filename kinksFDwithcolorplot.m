
endtime = 50;
L = 10;

dt = 1e-3;
tpoints = 0:dt:endtime;
tsize = length(tpoints);

dx = 1e-2;
xpoints = -L:dx:L;
xsize = length(xpoints);
energy = 1;
%initsol = @(x, t) tanh(lorentz*(energy*x + x0 - v*t)) - tanh(lorentz*(energy*x - x0 + v*t)) - 1;


function [phi, phi0, phi0slope] = kinksim(v, tpoints, xpoints, boundary, x0, numkinks, energy)

    endtime = tpoints(end);
    L = xpoints(end);
    dt = tpoints(2) - tpoints(1);
    dx = xpoints(2) - xpoints(1);
    tsize = length(tpoints);
    xsize = length(xpoints);

    %Parameters
    %boundary = 'p'; % d for Dirichlet, n for Neumann, p for wave-preserving

    %last parameter an 'energy' parameter. e = 1 gives no emission; e > 1 or < 1 gives radiation
    
    lorentz = 1 / (sqrt(1 - v^2));

    if numkinks == 1
        initsol = @(x, t) tanh(lorentz*(energy*x + x0 - v*t));
    end
    if numkinks == 2
        initsol = @(x, t) tanh(lorentz*(energy*x + x0 - v*t)) - tanh(lorentz*(energy*x - x0 + v*t)) - 1;
    end
    if numkinks == 3
        initsol = @(x, t) tanh(lorentz*(energy*x + x0 - v*t)) + tanh(lorentz*(energy*x - x0 + v*t)) - tanh(lorentz*(energy*x));
    end

    phi = NaN(xsize+2, tsize); %Initialise matrix to store evolution of system
    phi(2:end-1, 1) = initsol(xpoints, 0);  phi(1, 1) = phi(2, 1); phi(end, 1) = phi(end-1, 1);
    phi(2:end-1, 2) = initsol(xpoints, dt); phi(1, 2) = phi(2, 2); phi(end, 2) = phi(end-1, 2); % defines a wave moving to the right with speed v
    
    for t = 2:tsize-1
        phi(2:end-1, t+1) = (dt/dx)^2 .* (phi(3:end, t) - 2.*phi(2:end-1, t) + phi(1:end-2, t)) + dt^2 .* 2 .* phi(2:end-1, t) .* (1 - phi(2:end-1, t).^2) + 2 .* phi(2:end-1, t) - phi(2:end-1, t-1);
        switch boundary
            case 'd' % Dirichlet
                phi(1, t+1) = -1; phi(end, t+1) = 1;
            case 'n' % Neumann
                phi(1, t+1) = phi(2, t+1); phi(end, t+1) = phi(end-1, t+1);
            case 'p' % Wave-preserving
                phi(1, t+1) = phi(1, t) + (phi(3, t+1) - phi(2, t+1))*(dt/dx);             % left  (d/dt = d/dx)
                phi(end, t+1) = phi(end, t) - (phi(end-1, t+1) - phi(end-2, t+1))*(dt/dx); % right (d/dt = -d/dx)
        end
    end

    midpt = round(xsize/2); %Record midpoint movement to check total 'bounces' for different v
    phi0 = phi(midpt, :);
    phi0slope = (1/dx)*(phi(midpt+1, :) - phi(midpt, :));

    finalTime = tsize;

end

%Graph presets
fontSize = 24;
set(groot, defaultTextInterpreter='latex', ...
    defaultAxesTickLabelInterpreter='latex', ...
    defaultLegendInterpreter='latex', ...
    defaultAxesFontSize=fontSize, ...
    defaultTextFontSize=fontSize, ...
    defaultTextFontSizeMode='manual', ...
    defaultLegendFontSize=fontSize, ...
    defaultLegendFontSizeMode='manual')


% Motion at x = 0 after kink-antikink collision for different V

% i = 0;
% vrange = 0:0.01:0.99;
% data_out = zeros(length(vrange), 100001);
% for v = vrange
%     i = i + 1
%     [~, data_out_i] = kinksim(v);
%     data_out(i, :) = data_out_i;
% end
% 
% s = pcolor(data_out);
% s.FaceColor = 'interp';
% s.LineWidth = 0.5;
% colorbar
% set(s, 'EdgeColor', 'none')

%Test simple kink for error values
vtest = 0;
lorentztest = 1 / (sqrt(1 - vtest^2));
x0test = 0;
kink1 = @(x, t) tanh(lorentztest*(x + x0test - vtest*t));

%INDIVIDUAL EXTENSION

% phi = kinksim(vtest, tpoints, xpoints, 'p', 0, 1); %test kink
% plot(xpoints, phi(2:end-1, 1000)); hold on;
% plot(xpoints, kink1(xpoints, 1000*dt), 'r');

% [~, ~, phislope1] = kinksim(0, tpoints, xpoints, 'p', 0, 1, 0.5);
% [~, ~, phislope2] = kinksim(0, tpoints, xpoints, 'p', 0, 1, 1);
% [~, ~, phislope3] = kinksim(0, tpoints, xpoints, 'p', 0, 1, 2);
% 
% plot(tpoints, phislope1, LineWidth=2); hold on;
% plot(tpoints, phislope2, LineWidth=2); hold on;
% plot(tpoints, phislope3, LineWidth=2); hold on;
% legend('$\lambda=0.8$', '$\lambda=1$', '$\lambda=1.2$');
% title('$\frac{\partial{\phi}}{\partial{x}}$ at $x=0$ over time for different $\lambda$')
% ylabel('$\lambda$')
% xlabel('$t$')


%Initial conditions, energy numerical integral
% lambdas = [0.5 1 2];
% i = 0;
% 
% energies = zeros(3, 1);
% 
% for n = lambdas
%     i = i + 1;
%     subplot(2,3,i)
%     init_lambda_n = @(x, t) tanh(n*x);
%     plot(xpoints, init_lambda_n(xpoints));
%     title(['Kink shape, $\lambda = $', num2str(n)], fontsize=15)
%     subplot(2,3,i+3)
%     U = @(phi) 1/2*(1 - phi.^2).^2;
%     energy_density = @(x, t) 1/2.*((init_lambda_n(x+dx)-init_lambda_n(x))/dx).^2 + U(init_lambda_n(x));
%     plot(xpoints, energy_density(xpoints))
%     energies(i) = integral(energy_density, -5, 5);
%     ylim([0 3])
%     title(['Energy density, $\lambda = $', num2str(n)], fontsize=14)
% end
% 
% disp(energies)
% 
% sgtitle('Energy densities and initial condition shapes for different $\lambda$')




lambdarange = -4:0.01:4;
energies = zeros(length(lambdarange), 1);
energies1 = zeros(length(lambdarange), 1);
energies2 = zeros(length(lambdarange), 1);
i = 0;
for n = lambdarange
    i = i + 1;
    init_lambda_n = @(x, t) tanh(n*x);
    U = @(phi) 1/2*(1 - phi.^2).^2;
    energy_density = @(x, t) 1/2.*((init_lambda_n(x+dx)-init_lambda_n(x))/dx).^2 + U(init_lambda_n(x));
    E1 =  @(x, t) 1/2.*((init_lambda_n(x+dx)-init_lambda_n(x))/dx).^2;
    E2 =  @(x,t) U(init_lambda_n(x));
    energies(i) = integral(energy_density, -L, L);
    energies1(i) = integral(E1, -L, L);
    energies2(i) = integral(E2, -L, L);
end

plot(lambdarange, energies); hold on;
plot(lambdarange, energies1); hold on;
plot(lambdarange, energies2);
ylim([0 5])
xline(-1, '--')
xline(1, '--')
text(-1.5, 1.25, 'Stable antikink', fontsize=13)
text(0.5, 1.25, 'Stable kink', fontsize=13)
xlabel('$\lambda$')
ylabel('$E$')
title('Total energy for different $\lambda$')
legend('$E_{total}$', '$E_1$', '$E_2$')






% Numerical scheme resolution evaluation
% tres = 100;
% t_errors = zeros(1, tres);
% dtspace = logspace(-1, -5, tres);
% 
% tick = 0;
% for i_t = 1:tres
%     dt = dtspace(i_t);
%     tpoints = 0:dt:endtime;
%     tsize = length(tpoints);
% 
%     dx = 1e-2;
%     xpoints = -L:dx:L;
%     xsize = length(xpoints);
% 
%     phi = kinksim(vtest, tpoints, xpoints, 'p', x0test, 1);
%     error = abs(phi(2:end-1, end) - kink1(xpoints, endtime)'); %Numerical - Analytical
%     t_errors(i_t) = (max(error));
%     tick = tick + 1
% end
% 
% subplot(1,2,1)
% 
% loglog(dtspace, t_errors, LineWidth=2)
% title('Maximum error for varying $\Delta t$')
% xlabel('$\Delta t$')
% xlim([1e-5 1e-2])
% ylim([8e-6 2e-3])
% ylabel('Max error at $t=1$')
% 
% 
% xres = 100;
% x_errors = zeros(1, xres);
% dxspace = logspace(-1, -3, xres);
% 
% tick = 0;
% for i_x = 1:xres
%     dt = 1e-3;
%     tpoints = 0:dt:endtime;
%     tsize = length(tpoints);
% 
%     dx = dxspace(i_x);
%     xpoints = -L:dx:L;
%     xsize = length(xpoints);
% 
%     phi = kinksim(vtest, tpoints, xpoints, 'p', x0test, 1);
%     error = abs(phi(2:end-1, end) - kink1(xpoints, endtime)'); %Numerical - Analytical
%     x_errors(i_x) = (max(error));
%     tick = tick + 1
% end
% 
% %Display a log plot of the errors
% subplot(1,2,2)
% 
% loglog(dxspace, x_errors, Linewidth=2)
% title('Maximum error for varying $\Delta x$')
% xlabel('$\Delta x$')
% ylabel('Max error at $t=1$')


%Display a color plot of the current kink collision
testvelocities = [0.1, 0.2, 0.3];

%Values to sample from the matrix for fast plotting
tlongstep = 1/dt;
xlongstep = 1/dx;


% endtime = 70;
% L = 10;
% 
% dt = 1e-3;
% tpoints = 0:dt:endtime;
% tsize = length(tpoints);
% 
% dx = 1e-2;
% xpoints = -L:dx:L;
% xsize = length(xpoints);
% energy = 1;
% 
% %3 subplots with different initial velocities
% for i = 1:3
%     subplot(1,3,i)
%     phi = kinksim(testvelocities(i), tpoints, xpoints, 'p', 5, 2);
%     phi_trange = 1:tlongstep:endtime/dt;
%     phi_xrange = 1:xlongstep:xsize;
%     condensedphi = phi(phi_xrange, phi_trange);
%     size(condensedphi)
%     s = pcolor(1:endtime, -L:L,condensedphi);
%     s.FaceColor = 'interp';
%     s.LineWidth = 0.5;
%     colorbar
%     set(s, 'EdgeColor', 'none')
%     title(['v = ', num2str(testvelocities(i))]);
%     xlabel('t')
%     ylabel('x')
% end

% Test plots
% plot(xpoints, phi(2:end-1, 1)); hold on;
% plot(xpoints, phi(2:end-1, 1000));
% plot(xpoints, phi(2:end-1, 2000));


% Video

% endtime = tpoints(end)/dt;
% tstep = 500;
% frames = endtime/tstep;
% fig = figure(Name = 'Kink Dynamics Movie', NumberTitle = 'off');
% axis xy
% ax = gca;
% ax.NextPlot = 'replaceChildren';
% xlim([-L, L])
% ylim([min(phi, [], "all"), max(phi, [], "all")])
% title 'Kink dynamics'
% a_rand = num2str(rand);
% v = VideoWriter(a_rand, 'MPEG-4');
% open(v)
% 
% for j=1:frames+1
%     plot(xpoints, phi(2:end-1, tstep*(j-1)+1), LineWidth=3)
%     frame = getframe(fig);
%     writeVideo(v, frame)
% end
% close(v)