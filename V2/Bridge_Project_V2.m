%% Bridge Project methods of joints solver for truss force verification
clear, clc, close all

%% Global vars
W_extern=800; %% Pound Force *Placeholder
num_crossbeams = 7; 
L_roadDeck=18; %% Inches
Strength_Comp0=38.2;   %% MPa
Strength_Tensile0=69.0;%% MPa
Strength_Shear0 = 8.1; %% MPa
convert_MPa_to_Psi = 145.03773773; %% Psi/MPa
Strength_Comp = Strength_Comp0 * convert_MPa_to_Psi;   %% Psi
Strength_Tensile = Strength_Tensile0 * convert_MPa_to_Psi;%% Psi
Strength_Shear = Strength_Shear0 * convert_MPa_to_Psi; %% Psi
% [OLD] Strength_Shear = Strength_Tensile/2; %% Psi
EMod=10900;    %% MPa
p=420;         %% kg/m^3

joint_diameter = 0.177;     %in
member_width_thickness = (3/8);  %in
cross_sectional_area_tension = member_width_thickness * (member_width_thickness-joint_diameter);  %in^2
cross_sectional_area_compression = member_width_thickness^2;   %in^2


%% Method of Joints Solver
L=sym(3);
H=sym(5);         %% Changes to test
Ang=sqrt((H^2)+(L^2));
K=sqrt(((0.5*H)^2)+(L^2));
numJoint=16;

syms R_Ax R_Ay R_By F_AB F_AD F_BC F_BE F_CE F_CG F_CD F_DG F_EF F_EH F_FH F_FG F_FI F_GI F_HI F_HJ F_HK F_IK F_IL F_JK F_JM F_JN F_KL F_LO F_LN F_MN F_MP F_NO F_OP

EQ_1 = F_AD+((L/Ang)*F_AB)+R_Ax == 0;%
EQ_2 = R_Ay+((H/Ang)*F_AB) == 0;%
EQ_3 = F_BE-((L/Ang)*F_AB) == 0;%
EQ_4 = ((H/Ang)*F_AB)+F_BC == 0;%
EQ_5 = (((L)/K)*F_CE)+(((L)/K)*F_CG) == 0;  %
EQ_6 = F_BC+(((H/2)/K)*F_CE) == F_CD+(((H/2)/K)*F_CG);%
EQ_7 = F_AD == F_DG;%
EQ_8 = F_CD == 80;%
EQ_9 = F_BE+((L/K)*F_CE) == F_EH;%
EQ_10 = (((H/2)/K)*F_CE)+F_EF == 0;%
EQ_11 = (((L)/K)*F_FH) == -(((L)/K)*F_FI);%
EQ_12 = F_EF+(((H/2)/K)*F_FH) == F_FG+(((H/2)/K)*F_FI);%
EQ_13 = F_DG+((L/K)*F_CG) == F_GI;%
EQ_14 = F_FG+(((H/2)/K)*F_CG) == 80;%
EQ_15 = F_EH+((L/K)*F_FH) == F_HJ+((L/K)*F_HK);%
EQ_16 = (((H/2)/K)*F_FH)+F_HI+(((H/2)/K)*F_HK) == 0;%
EQ_17 = F_GI+((L/K)*F_FI) == F_IL+((L/K)*F_IK);% 
EQ_18 = F_HI+(((H/2)/K)*F_IK)+(((H/2)/K)*F_FI) == 80;%
EQ_19 = F_HJ == F_JM+((L/K)*F_JN);%
EQ_20 = F_JK+(((H/2)/K)*F_JN) == 0;%
EQ_21 = ((L/K)*F_HK)+((L/K)*F_IK) == 0;%
EQ_22 = F_JK+(((H/2)/K)*F_HK) == F_KL+(((H/2)/K)*F_IK);%
EQ_23 = F_IL == F_LO+((L/K)*F_LN);%
EQ_24 = F_KL+(((H/2)/K)*F_LN) == 80;%
EQ_25 = F_JM == ((L/Ang)*F_MP);%
EQ_26 = (((H)/Ang)*F_MP)+F_MN == 0;%
EQ_27 = (((L)/K)*F_JN)+((L/K)*F_LN) == 0; %
EQ_28 = F_MN+(((H/2)/K)*F_JN) == F_NO+(((H/2)/K)*F_LN);%
EQ_29 = F_OP == F_LO;%
EQ_30 = F_NO == 80;%
EQ_31 = F_OP+((L/Ang)*F_MP) == 0;
EQ_32 = ((H/Ang)*F_MP)+R_By == 0;


eqns=[EQ_1 EQ_2 EQ_3 EQ_4 EQ_5 EQ_6 EQ_7 EQ_8 EQ_9 EQ_10 EQ_11 EQ_12 EQ_13 EQ_14 EQ_15 EQ_16 EQ_17 EQ_18 EQ_19 EQ_20 EQ_21 EQ_22 EQ_23 EQ_24 EQ_25 EQ_26 EQ_27 EQ_28 EQ_29 EQ_30 EQ_31 EQ_32];
vars=[R_Ax R_Ay R_By F_AB F_AD F_BC F_BE F_CE F_CG F_CD F_DG F_EF F_EH F_FH F_FG F_FI F_GI F_HI F_HJ F_HK F_IK F_IL F_JK F_JM F_JN F_KL F_LO F_LN F_MN F_MP F_NO F_OP];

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

plot_k_truss_V2(forceValues, L, H);                    %plots forces, denoting value + tension/compression
plot_k_truss_fos_V2(member_FOS, forceValues, L, H);    %plots factor of safteys
plot_crossbeam(crossbeam);                          %plot of crossbeam force, stress, and FoS


%% File Saving

%% Export results to CSV
row_titles    = ["Force";"Normal Stress";"Shear Stress";"Bearing Stress"; ...
                 "FOS Normal";"FOS Shear";"FOS Bearing"];
column_titles = string(forceNames)';
outputMatrix  = double([forceValues; memberStresses; member_FOS]);

resultsTable = array2table(outputMatrix, 'VariableNames', column_titles, 'RowNames', row_titles);
writetable(resultsTable, 'bridge_results.csv', 'WriteRowNames', true);


