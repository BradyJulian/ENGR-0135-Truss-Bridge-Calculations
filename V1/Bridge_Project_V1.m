%% Bridge Project methods of joints solver for truss force verification
clear, clc, close all

%% Global vars
W_extern=800; %% Pound Force *Placeholder
num_crossbeams = 7; 
L_roadDeck=18; %% Inches
% FOS=2;         %% Placeholder Factor of Safety
Strength_Comp0=38.2;   %% MPa
Strength_Tensile0=69.0;%% MPa
Strength_Shear0 = 8.1; %% MPa
convert_MPa_to_Psi = 145.03773773; %% Psi/MPa
Strength_Comp = Strength_Comp0 * convert_MPa_to_Psi;   %% Psi
Strength_Tensile = Strength_Tensile0 * convert_MPa_to_Psi;%% Psi
Strength_Shear = Strength_Shear0 * convert_MPa_to_Psi; %% Psi
% [OLD CALCS] Strength_Shear = Strength_Tensile/2; %% Psi
EMod=10900;    %% MPa
p=420;         %% kg/m^3

joint_diameter = 0.164;     %in
member_width_thickness = (3/8);  %in
cross_sectional_area_tension = member_width_thickness * (member_width_thickness-joint_diameter);  %in^2
cross_sectional_area_compression = member_width_thickness^2;   %in^2

%Cost [$ C02_cost]
poplar_costs = [0.04 0.0007];      % per inch, 3/8" x 3/8" poplar
washer_costs = [0.04 0.0011];      % per washer, No. 8
nut_costs = [0.04 0.0057];         % per nut, 8-32
bolt_1in_costs = [0.09 0.0119];    % per bolt, 1" 8-32
bolt_1p5in_costs = [0.14 0.0164];  % per bolt, 1-1/2" 8-32

% costs = [0.04 0.0007;
%          0.04 0.0011;
%          0.04 0.0057;
%          0.09 0.0119;
%          0.14 0.0164];

%W_wood;        %% 1.22 g/in
%W_joints_1;    %% 3.4 g/joint
%W_joints_1_5;  %% 4.37 g/joint

%W_joints=W_joints_1+W_joints_1_5;
%W_bridge=W_wood+W_joints;
%=W_extern/(Cost*W_bridge);


%% Method of Joints Solver
L=sym(9)/4;
H=sym(5);         %% Changes to test
Ang=sqrt((H^2)+(L^2));
K=sqrt(((0.5*H)^2)+(L^2));
numJoint=22;

syms R_Ax R_Ay R_By F_AD F_AB F_BC F_BE F_CE F_CG F_CD F_DG F_EH F_EF F_HF F_FJ F_FG F_GJ F_HK F_HI F_IK F_IL F_IJ F_KM F_KN F_KL F_JL F_LO F_LN F_MP F_MQ F_MN F_NO F_OR F_OQ F_PS F_PT F_PQ F_RQ F_RT F_RU F_SV F_ST F_TU F_UV

EQ_1 = F_AD+((L/Ang)*F_AB)+R_Ax == 0;
EQ_2 = R_Ay+((H/Ang)*F_AB) == 0;
EQ_3 = F_BE-((L/Ang)*F_AB) == 0;
EQ_4 = ((H/Ang)*F_AB)+F_BC == 0;
EQ_5 = (((L)/K)*F_CE)+(((L)/K)*F_CG) == 0;  
EQ_6 = F_BC+(((H/2)/K)*F_CE) == F_CD+(((H/2)/K)*F_CG);
EQ_7 = F_AD == F_DG;
EQ_8 = F_CD == 400/7;
EQ_9 = F_BE+((L/K)*F_CE) == F_EH;
EQ_10 = (((H/2)/K)*F_CE)+F_EF == 0;
EQ_11 = (((L)/K)*F_HF) == -(((L)/K)*F_FJ); 
EQ_12 = F_EF+(((H/2)/K)*F_HF) == F_FG+(((H/2)/K)*F_FJ);
EQ_13 = F_DG+((L/K)*F_CG) == F_GJ;
EQ_14 = F_FG+(((H/2)/K)*F_CG) == 400/7;
EQ_15 = F_EH+((L/K)*F_HF) == F_HK;
EQ_16 = (((H/2)/K)*F_HF)+F_HI == 0;
EQ_17 = (((L)/K)*F_IK) == -(((L)/K)*F_IL); 
EQ_18 = F_HI+(((H/2)/K)*F_IK) == F_IJ+(((H/2)/K)*F_IL);
EQ_19 = F_GJ+((L/K)*F_FJ) == F_JL;
EQ_20 = F_IJ+(((H/2)/K)*F_FJ) == 400/7;
EQ_21 = F_HK+((L/K)*F_IK) == F_KM+((L/K)*F_KN);
EQ_22 = F_KL+(((H/2)/K)*F_IK)+(((H/2)/K)*F_KN) == 0;
EQ_23 = F_JL+((L/K)*F_IL) == F_LO+((L/K)*F_LN);
EQ_24 = F_KL+(((H/2)/K)*F_IL)+(((H/2)/K)*F_LN) == 400/7;
EQ_25 = F_MP+((L/K)*F_MQ) == F_KM;
EQ_26 = (((H/2)/K)*F_MQ)+F_MN == 0;
EQ_27 = (((L)/K)*F_KN) == -(((L)/K)*F_LN); 
EQ_28 = F_MN+(((H/2)/K)*F_KN) == F_NO+(((H/2)/K)*F_LN);
EQ_29 = F_OR+((L/K)*F_OQ) == F_LO;
EQ_30 = F_NO+(((H/2)/K)*F_OQ) == 400/7;
EQ_31 = F_PS+((L/K)*F_PT) == F_MP;
EQ_32 = (((H/2)/K)*F_PT)+F_PQ == 0;
EQ_33 = (((L)/K)*F_MQ) == -(((L)/K)*F_OQ); 
EQ_34 = F_PQ+(((H/2)/K)*F_MQ) == F_RQ+(((H/2)/K)*F_OQ);
EQ_35 = F_RU+((L/K)*F_RT) == F_OR;
EQ_36 = F_RQ+(((H/2)/K)*F_RT) == 400/7;
EQ_37 = F_PS == ((L/Ang)*F_SV);
EQ_38 = F_ST+((H/Ang)*F_SV) == 0;
EQ_39 = (((L)/K)*F_PT) == -(((L)/K)*F_RT); 
EQ_40 = F_ST+(((H/2)/K)*F_PT) == F_TU+(((H/2)/K)*F_RT);
EQ_41 = F_UV == F_RU;
EQ_42 = F_TU == 400/7;
EQ_43 = ((L/Ang)*F_SV)+F_UV == 0;
EQ_44 = R_By == -((H/Ang)*F_SV);

eqns=[EQ_1 EQ_2 EQ_3 EQ_4 EQ_5 EQ_6 EQ_7 EQ_8 EQ_9 EQ_10 EQ_11 EQ_12 EQ_13 EQ_14 EQ_15 EQ_16 EQ_17 EQ_18 EQ_19 EQ_20 EQ_21 EQ_22 EQ_23 EQ_24 EQ_25 EQ_26 EQ_27 EQ_28 EQ_29 EQ_30 EQ_31 EQ_32 EQ_33 EQ_34 EQ_35 EQ_36 EQ_37 EQ_38 EQ_39 EQ_40 EQ_41 EQ_42 EQ_43 EQ_44];
vars=[R_Ax R_Ay R_By F_AD F_AB F_BC F_BE F_CE F_CG F_CD F_DG F_EH F_EF F_HF F_FJ F_FG F_GJ F_HK F_HI F_IK F_IL F_IJ F_KM F_KN F_KL F_JL F_LO F_LN F_MP F_MQ F_MN F_NO F_OR F_OQ F_PS F_PT F_PQ F_RQ F_RT F_RU F_SV F_ST F_TU F_UV];

solved_forces = solve(eqns,vars);


%% Stress calculations
forceValues = -struct2array(solved_forces);
forceNames = fieldnames(solved_forces);
[~,num_forces] = size(forceValues);

memberStresses = ones(3,num_forces);    %normal, shear, and bearing
member_FOS = ones(3,num_forces);        %normal, shear, and bearing
i=1;

for force = forceValues
    if(forceNames(i) ~= "R_Ax" && forceNames(i) ~= "R_Ay" && forceNames(i) ~= "R_By")
        %Normal and Bearing Stresses [Psi]
        if(force>0)         %positive force, compression by method of joints
            memberStresses(1,i) = force/cross_sectional_area_compression;           %normal (compression)
            member_FOS(1,i) = Strength_Comp/abs(memberStresses(1,i));

            memberStresses(3,i) = force/(member_width_thickness*joint_diameter);    %bearing
            member_FOS(3,i) = Strength_Comp/abs(memberStresses(3,i));

        elseif(force<0)     %negative force, member in tension by method of joints
            memberStresses(1,i) = force/cross_sectional_area_tension;               %normal (tension)
            member_FOS(1,i) = Strength_Tensile/abs(memberStresses(1,i));

            memberStresses(3,i) = force/(member_width_thickness*joint_diameter);    %bearing
            member_FOS(3,i) = Strength_Tensile/abs(memberStresses(3,i));
        end
    
        %Shear Stresses [Psi]
        memberStresses(2,i) = force/(2*cross_sectional_area_compression);       %max shear stress
        member_FOS(2,i) = Strength_Shear/abs(memberStresses(2,i));

    else
        memberStresses(:,i) = 0;
        member_FOS(:,i) = inf;
    end 
    i=i+1;
end

max_weight_held = W_extern*min(min(member_FOS));    %lbf
max_compressive_stress = max(memberStresses(1,:));      %lbf, uses max bc compression is positive in method of joints
max_tensile_stress = min(memberStresses(1,:));          %lbf, uses min bc tension is negative in method of joints

shearing_force_per_crossbeam = W_extern/num_crossbeams; 
shearing_stress_crossbeams = shearing_force_per_crossbeam/cross_sectional_area_compression;
shearing_FoS = Strength_Shear/shearing_stress_crossbeams;

%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ------------ Acknowledgement of use of Ai ------------ % 
% For the following visualization code, prompts were used to generate
% functions to visualize our design. Claude was the LLM used for prompts,
% and a record of prompts/claude project were kept. Our group found it
% fitting, as the AI-generated code simply provided an easy visual model of the given
% truss (rather than running calculations or performing analysis), fitting
% with its use as a tool rather than a crutch.
%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Visualization
forceValues = double(forceValues);
L = double(L);
H = double(H);

crossbeam.force  = shearing_force_per_crossbeam;   %lbf
crossbeam.stress = shearing_stress_crossbeams;     %psi
crossbeam.FoS    = shearing_FoS;

plot_k_truss(forceValues, L, H);                    %plots forces, denoting value + tension/compression
plot_k_truss_fos(member_FOS, forceValues, L, H);    %plots factor of safteys
plot_crossbeam(crossbeam);                          %plot of crossbeam force, stress, and FoS


%% File Saving

%% Export results to CSV
row_titles    = ["Force";"Normal Stress";"Shear Stress";"Bearing Stress"; ...
                 "FOS Normal";"FOS Shear";"FOS Bearing"];
column_titles = string(forceNames)';
outputMatrix  = double([forceValues; memberStresses; member_FOS]);

resultsTable = array2table(outputMatrix, 'VariableNames', column_titles, 'RowNames', row_titles);
writetable(resultsTable, 'bridge_results.csv', 'WriteRowNames', true);


