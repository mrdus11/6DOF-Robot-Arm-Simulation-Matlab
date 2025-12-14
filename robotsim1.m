Ti =[0.3536   -0.7071   -0.6124   -1.1774; -0.8660   -0.0000   -0.5000    3.0801; 0.3536    0.7071   -0.6124   -1.8342; 0 0 0 1];
Tf =[0.3536   -0.7071   -0.6124   6; -0.8660   -0.0000   -0.5000    4; 0.3536    0.7071   -0.6124   -1.8342; 0 0 0 1];
main1(Ti,Tf)


syms th1 th2 th4 th5 th6 d3 real

L1 = 5;
L2 = 4; % Define length L2
L4 = 5; % Define length L4
L5 = 2.5; % Define length L5

% ---- Define given T matrices ----

T01 = [ cos(th1)  -sin(th1)  0  0;
       sin(th1) cos(th1)  0  0;
        0        0         1  L1;
        0        0         0  1 ];

T12 = [ cos(th2) -sin(th2) 0  0;
       0              0   1  0;
       -sin(th2) -cos(th2)  0  0;
       0         0      0     1 ];

T23 = [ 0  1   0    L2;
       0   0  1   d3;
       1   0   0    0;
       0   0   0    1 ];

T34 = [ cos(th4)  -sin(th4)  0  0;
       0            0        1  0;
      -sin(th4)   -cos(th4)  0  0;
       0         0           0  1 ];

T45 = [ cos(th5)  -sin(th5)  0 0;
       0   0  -1   -L4;
       sin(th5)  cos(th5)    0   0;
       0          0    0         1 ];

T56 = [ cos(th6) -sin(th6)  0  0;
       0   0  1   0;
       -sin(th6)  -cos(th6) 0   0;
       0          0    0         1 ];

T67 = [ 1  0  0  0;
       0  1  0  0;
       0  0  1  L5;
       0  0  0  1 ];
%%

%%
% --- Compute all intermediate transforms ---

T02 = simplify(T01*T12);
T03 = simplify(T02*T23);
T04 = simplify(T03*T34);
T05 = simplify(T04*T45);
T06 = simplify(T05*T56);
T07 = simplify(T06*T67);

tl4 = [1 0 0 4; 0 1 0 0; 0 0 1 0; 0 0 0 1];
tdi = T02*tl4;




%% Extracting P07 from T07

P07 = T07(1:3, 4); % Extract the position vector from the transformation matrix T07

%finding linear jacobian 
x = P07(1);
y = P07(2);
z = P07(3);
% Compute the linear Jacobian matrix for the end-effector position
Jv = [diff(x, th1), diff(x, th2),diff(x,d3) diff(x, th4), diff(x, th5), diff(x, th6);
    diff(y, th1), diff(y, th2), diff(y, d3), diff(y, th4), diff(y, th5), diff(y, th6);
    diff(z, th1), diff(z, th2), diff(z, d3), diff(z, th4), diff(z, th5), diff(z, th6)];
%disp(Jv)



%%
function J = jacobian1(q)


th1 =q(1);
th2 = q(2);
th4 = q(4);
th5 = q(5);
th6 = q(6);
d3 = q(3);

j11 = (5*sin(th5)*(cos(th1)*cos(th4) + sin(th1)*sin(th2)*sin(th4)))/2 - sin(th1)*(4*cos(th2) - d3*sin(th2)) - 5*cos(th1)*sin(th4) + 5*cos(th4)*sin(th1)*sin(th2) - (5*cos(th2)*cos(th5)*sin(th1))/2;
j21 =  cos(th1)*(4*cos(th2) - d3*sin(th2)) - 5*sin(th1)*sin(th4) + (5*sin(th5)*(cos(th4)*sin(th1) - cos(th1)*sin(th2)*sin(th4)))/2 + (5*cos(th1)*cos(th2)*cos(th5))/2 - 5*cos(th1)*cos(th4)*sin(th2);
j31 = 0;
j41=0;
j51=0;
j61 =1;

j12 = - cos(th1)*(4*sin(th2) + d3*cos(th2)) - 5*cos(th1)*cos(th2)*cos(th4) - (5*cos(th1)*cos(th5)*sin(th2))/2 - (5*cos(th1)*cos(th2)*sin(th4)*sin(th5))/2;
j22 = - sin(th1)*(4*sin(th2) + d3*cos(th2)) - (5*cos(th5)*sin(th1)*sin(th2))/2 - 5*cos(th2)*cos(th4)*sin(th1) - (5*cos(th2)*sin(th1)*sin(th4)*sin(th5))/2;
j32 = 5*cos(th4)*sin(th2) - (5*cos(th2)*cos(th5))/2 - 4*cos(th2) + d3*sin(th2) + (5*sin(th2)*sin(th4)*sin(th5))/2;
j42 = -sin(th1);
j52 = cos(th1);
j62 =0;

j13= -cos(th1)*sin(th2);
j23 = -sin(th1)*sin(th2);
j33 = -cos(th2);
j43 =0; 
j53 =0;
j63 =0;

j14 = 5*cos(th1)*sin(th2)*sin(th4) - (5*sin(th5)*(sin(th1)*sin(th4) + cos(th1)*cos(th4)*sin(th2)))/2 - 5*cos(th4)*sin(th1);
j24 = 5*cos(th1)*cos(th4) + (5*sin(th5)*(cos(th1)*sin(th4) - cos(th4)*sin(th1)*sin(th2)))/2 + 5*sin(th1)*sin(th2)*sin(th4);
j34 = 5*cos(th2)*sin(th4) - (5*cos(th2)*cos(th4)*sin(th5))/2;
j44 = cos(th1)*cos(th2);
j54 =cos(th2)*sin(th1);
j64 = -sin(th2);

j15 =(5*cos(th5)*(cos(th4)*sin(th1) - cos(th1)*sin(th2)*sin(th4)))/2 - (5*cos(th1)*cos(th2)*sin(th5))/2;
j25=  - (5*cos(th5)*(cos(th1)*cos(th4) + sin(th1)*sin(th2)*sin(th4)))/2 - (5*cos(th2)*sin(th1)*sin(th5))/2;
j35 = (5*sin(th2)*sin(th5))/2 - (5*cos(th2)*cos(th5)*sin(th4))/2;
j45 = - sin(th1)*sin(th4) - cos(th1)*cos(th4)*sin(th2);
j55 = cos(th1)*sin(th4) - cos(th4)*sin(th1)*sin(th2);
j65 = -cos(th2)*cos(th4);

j16= 0;
j26 =0;
j36 =0;
j46 = sin(th5)*(cos(th4)*sin(th1) - cos(th1)*sin(th2)*sin(th4)) + cos(th1)*cos(th2)*cos(th5);
j56 = cos(th2)*cos(th5)*sin(th1) - sin(th5)*(cos(th1)*cos(th4) + sin(th1)*sin(th2)*sin(th4));
j66 = - cos(th5)*sin(th2) - cos(th2)*sin(th4)*sin(th5);

J = [j11 j12 j13 j14 j15 j16;
     j21 j22 j23 j24 j25 j26;
     j31 j32 j33 j34 j35 j36;
     j41 j42 j43 j44 j45 j46;
     j51 j52 j53 j54 j55 j56;
     j61 j62 j63 j64 j65 j66];



end


%% forward kinematics

function T = forwardk(q)

th1 =q(1);
th2 = q(2);
th4 = q(4);
th5 = q(5);
th6 = q(6);
d3 = q(3);

L1 = 5;
L2 = 4; % Define length L2
L4 = 5; % Define length L4
L5 = 2.5; % Define length L5

% ---- Define given T matrices ----

T01 = [ cos(th1)  -sin(th1)  0  0;
       sin(th1) cos(th1)  0  0;
        0        0         1  L1;
        0        0         0  1 ];

T12 = [ cos(th2) -sin(th2) 0  0;
       0              0   1  0;
       -sin(th2) -cos(th2)  0  0;
       0         0      0     1 ];

T23 = [ 0  1   0    L2;
       0   0  1   d3;
       1   0   0    0;
       0   0   0    1 ];

T34 = [ cos(th4)  -sin(th4)  0  0;
       0            0        1  0;
      -sin(th4)   -cos(th4)  0  0;
       0         0           0  1 ];

T45 = [ cos(th5)  -sin(th5)  0 0;
       0   0  -1   -L4;
       sin(th5)  cos(th5)    0   0;
       0          0    0         1 ];

T56 = [ cos(th6) -sin(th6)  0  0;
       0   0  1   0;
       -sin(th6)  -cos(th6) 0   0;
       0          0    0         1 ];

T67 = [ 1  0  0  0;
       0  1  0  0;
       0  0  1  L5;
       0  0  0  1 ];

% --- Compute all intermediate transforms ---

T02 = T01*T12;
T03 = T02*T23;
T04 = T03*T34;
T05 = T04*T45;
T06 = T05*T56;
T07 = T06*T67;

T = zeros(4,4,7);   % 7 transformation matrices, each 4×4
T(:,:,1) = T01;
T(:,:,2) = T02;
T(:,:,3) = T03;
T(:,:,4) = T04;
T(:,:,5) = T05;
T(:,:,6) = T06;
T(:,:,7) = T07;

end




%% Main

function  main1(Tinitial, Tfinal)

reachibilty(Tinitial,Tfinal) %checks  if Ti and Tf can be reached
orthogonality(Tinitial,Tfinal) % checks if Ti and Tf meets orthogonality requirments

time=5;
n_steps = 1000;

dt =time/n_steps;

traj = linear_trajectory(Tinitial,Tfinal,n_steps);
disp(size(traj))

qi = [0 pi/4 1 pi/3 pi/2 pi/2]';
disp(qi)
Pi = Tinitial(1:3,4);
Pf =Tfinal(1:3,4);

v = (Pf-Pi)/time;
Xdot =[v;0;0;0]; 

q_history =zeros(6,n_steps);
qdot_hisory = zeros(6,n_steps);
X_history = zeros(6,n_steps);
Jdet_history =zeros(n_steps);

Tmi = forwardk(qi);
x_links = zeros(7,1);
y_links = zeros(7,1);
for k = 1:7
    x_links(k) = Tmi(1,4,k);
    y_links(k) = Tmi(2,4,k);
    z_links(k) = Tmi(3,4,k);
end

tl4 = [ 0  1   0    4;
       0   0  1   0;
       1   0   0    0;
       0   0   0    1 ];
tdi = Tmi(:,:,2)*tl4;
pdi = tdi(1:3,4);

figure('Name','3D 6DOF - Initial Pose');
hold on;
plot3(x_links(1:2), y_links(1:2), [0,5], 'b', 'LineWidth', 3); % link1
plot3([0,pdi(1)], [0,pdi(2)], [5,pdi(3)], 'g', 'LineWidth', 3); % link2
plot3([pdi(1),x_links(4)], [pdi(2),y_links(4)], [pdi(3),z_links(4)], 'm', 'LineWidth', 3); % link3
plot3(x_links(4:5), y_links(4:5), z_links(4:5), 'c', 'LineWidth', 3); % link4
plot3(x_links(5:6), y_links(5:6), z_links(5:6), 'y', 'LineWidth', 3); % link5
plot3(x_links(6:7), y_links(6:7), z_links(6:7), 'r', 'LineWidth', 3); % link6

xlabel('X'); ylabel('Y'); title('Initial Pose'); axis equal; grid on;view(45, 25); hold off;

% live figure (handles for each link)

figure('Name','3D  6DOF - Simulation');
hold on;
h_links = gobjects(6,1);
h_links(1) = plot3(x_links(1:2), y_links(1:2), [0,5], 'b', 'LineWidth', 3);
h_links(2) = plot3([0,pdi(1)], [0,pdi(2)], [5,pdi(3)], 'g', 'LineWidth', 3);
h_links(3) = plot3([pdi(1),x_links(4)], [pdi(2),y_links(4)], [pdi(3),z_links(4)], 'm', 'LineWidth', 3);
h_links(4) = plot3(x_links(4:5), y_links(4:5), z_links(4:5), 'c', 'LineWidth', 3);
h_links(5) = plot3(x_links(5:6), y_links(5:6), z_links(5:6), 'y', 'LineWidth', 3);
h_links(6) = plot3(x_links(6:7), y_links(6:7), z_links(6:7), 'r', 'LineWidth', 3);

xlabel('X'); ylabel('Y'); title('3D  6DOF'); axis equal;view(45, 25); grid on; hold off;
for i = 1:n_steps
    
    J = jacobian1(qi);
    jdet= det(J);           %find determinant of Jacobian
    Jdet_history(i) =jdet;  %saves values of Jacobian determinan

    q_history(:,i) = qi;    %saves values of q

    Tii = forwardk(qi);
    Pii = Tii(1:3,4,7);       %extracts values of Px Py Pz
    Rxyz = FixedAngle(Tii(:,:,7)); %Finds values of Rx Ry Rz
    Xii = [Pii;Rxyz];
    X_history(:,i)= Xii;   %saves values of Cartesian coordintes Px Py Pz Rx Ry Rz

    
    qdot =inv(J)*Xdot;   % returns 6x1

    qdot_hisory(:,i) = qdot; %saves qdot values

    
    qi = qi + qdot*dt; % Update initial joint values based on velocity

    Tmi = forwardk(qi);
    for k = 1:7
        x_links(k) = Tmi(1,4,k);
        y_links(k) = Tmi(2,4,k);
    end
    tdi = Tmi(:,:,2)*tl4;
    pdi = tdi(1:3,4);
    % update plot lines
    pause(0.01);
    set(h_links(1), 'XData', x_links(1:2), 'YData', y_links(1:2), 'ZData', [0,5]);
    set(h_links(2), 'XData', [0,pdi(1)], 'YData', [0,pdi(2)],'ZData', [5,pdi(3)]);
    set(h_links(3), 'XData', [pdi(1),x_links(4)], 'YData', [pdi(2),y_links(4)],'ZData', [pdi(3),z_links(4)]);
    set(h_links(4), 'XData', x_links(4:5), 'YData', y_links(4:5),'ZData', z_links(4:5));
    set(h_links(5), 'XData', x_links(5:6), 'YData', y_links(5:6),'ZData', z_links(5:6));
    set(h_links(6), 'XData', x_links(6:7), 'YData', y_links(6:7),'ZData', z_links(6:7));
    
    
    
    
    
end

disp(qi)
ttt = forwardk(qi);
disp(ttt)
plot_all(q_history,qdot_hisory,X_history,Jdet_history)
disp(Tmi)
end

%% Find Rx Ry Rz
function Rxyz = FixedAngle(T)


%   beta  = atan2( -r31, sqrt(r11^2 + r21^2) )
%   alpha = atan2( r21/cbeta, r11/cbeta )
%   gamma = atan2( r32/cbeta, r33/cbeta )
%

    % Extract rotation matrix elements
    r11 = T(1,1); r12 = T(1,2); r13 = T(1,3);
    r21 = T(2,1); r22 = T(2,2); r23 = T(2,3);
    r31 = T(3,1); r32 = T(3,2); r33 = T(3,3);

    % ----- Compute beta (Eq. 2.66) -----
    denom = sqrt(r11^2 + r21^2);   % always >= 0
    beta = atan2(-r31, denom);     % forces beta ∈ [-pi/2 , +pi/2]

    % cos(beta)
    cb = cos(beta);
    tol = 1e-8;  % tolerance for detecting gimbal lock

    if abs(cb) > tol
        % ----- Normal case (no gimbal lock) -----
        alpha = atan2( r21/cb, r11/cb );
        gamma = atan2( r32/cb, r33/cb );

    else
        % ----- Gimbal lock cases (Eq. 2.67–2.68) -----
        alpha = 0.0;  % convention in the book

        if abs(beta - pi/2) < tol
            % beta = +90 deg
            gamma = atan2(r12, r22);   % Eq. 2.67

        elseif abs(beta + pi/2) < tol
            % beta = -90 deg
            gamma = -atan2(r12, r22);  % Eq. 2.68

       
        end
    end
    Rxyz =[gamma;beta;alpha]; % Rx Ry Rz
end



%% Orthogonality check

function orth = orthogonality(Ti , Tf)

Xi = Ti(1:3,1);
Yi = Ti(1:3,2);
Zi = Ti(1:3,3);

Xf = Tf(1:3,1);
Yf = Tf(1:3,2);
Zf = Tf(1:3,3);

XYi =Xi'*Yi;
XZi = Xi'*Zi;
YZi = Yi'*Zi;

XYf =Xf'*Yf;
XZf = Xf'*Zf;
YZf = Yf'*Zf;

if XYi ~= 0 && XZi ~= 0 && YZi ~= 0
 
    error('MatrixError:InvalidValues', ...
        'Error: Ti matrix is wrong because doesnt meet orthogonality');
end

if XYf ~= 0 && XZf ~= 0 && YZf ~= 0
 
    error('MatrixError:InvalidValues', ...
        'Error: Tf matrix is wrong because doesnt meet orthogonality');
end

orth =true;
end

%% Reachibilty of Matrix 

function reach = reachibilty(Ti,Tf)

xi= Ti(1,4);
yi = Ti(2,4);
zi = Ti(3,4);


xf= Tf(1,4);
yf = Tf(2,4);
zf = Tf(3,4);

disti = sqrt(xi^2+yi^2+zi^2);
distf = sqrt(xf^2+yf^2+zf^2);

if disti >= 20
 
    error('MatrixError:InvalidValues', ...
        'Error: Ti matrix is out of reach zone');
end

if distf >= 20
 
    error('MatrixError:InvalidValues', ...
        'Error: Tf matrix is out of reach zone');
end

reach = true;
end



%%
function plot_all(q_hist, qdot_hist, X_hist, detJ)
% q_hist     : 6 x N joint angles
% qdot_hist  : 6 x N joint velocities
% X_hist     : 6 x N Cartesian coordinates [x;y;z;roll;pitch;yaw]
% detJ       : 1 x N determinant of Jacobian

    N = size(q_hist,2);
    t = 1:N;   % simple time index

    % -------- 1) Joint angles --------
    figure;
    plot(t, q_hist.');
    xlabel('Time step'); ylabel('Joint angles');
    title('Joint Angles vs Time');
    grid on; legend('q1','q2','d3','q4','q5','q6');

    % -------- 2) Joint velocities --------
    figure;
    plot(t, qdot_hist.');
    xlabel('Time step'); ylabel('Joint velocities');
    title('Joint Velocities vs Time');
    grid on; legend('qd1','qd2','dd3','qd4','qd5','qd6');

    % -------- 3) Cartesian coordinates --------
    figure;
    
    plot(t, X_hist.');
    xlabel('Time step'); ylabel('Cartesian Coordinates');
    title(' (Px, Py, Pz, Rx, Ry, Rz)');
    legend('Px','Py','Pz', 'Rx', 'Ry', 'Rz'); grid on;

   

    % -------- 4) Determinant of Jacobian --------
    figure;
    plot(t, detJ, 'LineWidth',1.3);
    xlabel('Time step'); ylabel('det(J)');
    title('Determinant of J vs Time');
    grid on;

end

%% Trajectory 
function [traj]=linear_trajectory(Ti,Tf,n)

xi=Ti(1,4);
yi =Ti(2,4);
zi = Ti(3,4);

xf=Tf(1,4);
yf=Tf(2,4);
zf =Tf(3,4);

%calculate step size 
dx=(xf-xi)/n;
dy=(yf-yi)/n;
dz= (zf-zi)/n;
%pre allocate the trajectory matrix for speed
%not strictly necessary, but good programming practice
traj = zeros(n,3);

%establish trajectory matrix
for j=1:n
  traj(j,1)=xi+j*dx;
  traj(j,2)=yi+j*dy;
  traj(j,3)=zi +dz;
end

end


