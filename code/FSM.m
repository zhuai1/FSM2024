clc;
%% PCC,NSC,GO 都是给PPI网络中的边赋值，考虑将这三个特征融合，
%{
考虑修改NSC中的的计算三角形数目的方式，修改为=通过GO_sim信息计算两个蛋白质之间的
相似性，通过语义相似计算邻居相似度应该更加的合理。

%}

%% 导入PPI网络
PIN='Nucleus_PPI.txt'
% PIN='filterPPI1.txt';
DATAfile_r=PIN;
fid_r = fopen(DATAfile_r,'r'); %open file
Df_r = textscan(fid_r,'%s%s'); %read file
fclose(fid_r); %close file success 0,fail -1
Pro = union(Df_r{1},Df_r{2}); %用union取并集，Pro存放网络中的所有蛋白质
number = length(Pro); %number是蛋白质总数


%% 创建邻接矩阵
[bool,edge(:,1)] = ismember(Df_r{1},Pro); %edge以蛋白质编号的形式存放网络中的所有边
[bool,edge(:,2)] = ismember(Df_r{2},Pro);
AdjMatrix = zeros(number); %AdjMatrix为邻接矩阵
for i = 1:length(Df_r{1}) %length(Df_r{1})是网络的边数
    AdjMatrix(edge(i,1),edge(i,2)) = 1;
    AdjMatrix(edge(i,2),edge(i,1)) = 1;
end


%% 打开基因表达数据文件
IN='yeastgenedata.txt';
fin = fopen(IN,'r'); %open file
Din = textscan(fin,'%s%s%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f%f'); %read file
fclose(fin); %close file success 0,fail -1
express=cat(2,Din{3},Din{4},Din{5},Din{6},Din{7},Din{8},Din{9},Din{10},Din{11},Din{12},Din{13},Din{14},Din{15},Din{16},Din{17},Din{18},Din{19},Din{20},Din{21},Din{22},Din{23},Din{24},Din{25},Din{26},Din{27},Din{28},Din{29},Din{30},Din{31},Din{32},Din{33},Din{34},Din{35},Din{36},Din{37},Din{38});
%Protein = union(Din{1},Din{2}); %用union取并集，Pro存放网络中的所有蛋白质

%%  to build genedata matrix
[bool1,edgeG(:,1)] = ismember(Pro,Din{2});
Matrix=zeros(number,36);
for i=1:number
    if bool1(i,1)==1
        for j =1:36
            Matrix(i,j)=express(edgeG(i,1),j);  % genedata matrix
        end
    end
end






%% 计算基因表达矩阵的均值和方差
standarddeviation=zeros(number,1);
standarddeviation=std(Matrix,0,2);  %存放的是算每一列/行的标准偏差 ，0代表除以N-1，2按照行求标准差
meanvalue=zeros(number,1);
meanvalue=mean(Matrix,2);%均值


%% 计算PCC
PCCMatrix=zeros(number);
ppc=zeros(length(Df_r{1}),1);
for i = 1:length(Df_r{1}) %length(Df_r{1})是网络的边数
    for j=1:36
        if standarddeviation(edge(i,1),1) ~=0 & standarddeviation(edge(i,2),1) ~=0
            ppc(i,1) =  ppc(i,1)+(( Matrix(edge(i,1),j)-meanvalue(edge(i,1),1))/standarddeviation(edge(i,1),1) * ( Matrix(edge(i,2),j)-meanvalue(edge(i,2),1))/standarddeviation(edge(i,2),1)) ;
        end
    end
    PCCMatrix(edge(i,1),edge(i,2)) = ppc(i,1)/35;
    PCCMatrix(edge(i,2),edge(i,1)) = ppc(i,1)/35;
    %PCCMatrix(edge(i,2),edge(i,1)) = 1;
end

sumpcc=sum(PCCMatrix,2);
Sumpcc=atan(sumpcc)*2/pi;


% %% 归一化
% for i = 1 : number
%     Sumpcc(i)= (sumpcc(i)-min(sumpcc))/(max(sumpcc)-min(sumpcc));
% end



%% 计算动态阈值
Act_th=zeros(number,1);
for i = 1 : number
    Act_th(i) = meanvalue(i) + 3 * standarddeviation(i) * (1-(1/(1+standarddeviation(i)*standarddeviation(i))));
end

%% 基因表达活性矩阵
for i = 1 : number
    if Act_th(i)~=0
        for j = 1 :36
            if Matrix(i,j)>Act_th(i)
                Matrix(i,j) = 1;
            else
                Matrix(i,j) = 0;
            end
        end
    end
end
%% PPI网络去噪，并计算它们的degree
for i = 1:number
    for j = 1 : number
        if AdjMatrix(i,j) == 1
            
            MM =  Matrix(i,:)+ Matrix(j,:);
            PP(i,j) = length(find(MM==2));
            if PP(i,j) == 0
                AdjMatrix(i,j) = 0;
            end
        end
    end
end

datestr(now)

%% 导入GO_sim数据

[num,txt,raw]=xlsread('.\data\GO_sim1_5093.csv');
GO_Matrix1 = zeros(5093,5093);
GO_Matrix1=raw(:,2:5094);
GO_Matrix1=GO_Matrix1(2:5094,:);
GO_Matrix=transpose(cell2mat(GO_Matrix1));



% load('D:\2021-gx\shiyancode\2023code\PSO_NSC\data\GO_semanticsim_value_DIP_PPI_5093.mat')
% GO_data = result_P;
% GO_Matrix = zeros(number); %AdjMatrix为邻接矩阵
% for i = 1:length(Df_r{1}) %length(Df_r{1})是网络的边数
%     GO_Matrix(edge(i,1),edge(i,2)) = GO_data(i);
%     GO_Matrix(edge(i,2),edge(i,1)) = GO_data(i);
% end
%
%
% GO_sim = sum(GO_Matrix,2);
% GO_sim = GO_sim/max(GO_sim);


GO_AdjMatrix= AdjMatrix.*GO_Matrix;


SparseAdjMatrix = sparse(AdjMatrix); %sparse求稀疏矩阵，用于保存，节省空间
degree = sum(AdjMatrix,2);






%% 计算NGO值
load('.\data\nsc.mat')
% NS= zeros(number,number);  %ECC为边聚集系数矩阵
% parfor i = 1:number
%     for j = 1:number
%         neighbornumber=0;
%         if ( AdjMatrix(i,j) ~=0)
%             for k=1:number
%                 if(k~=j)&&(k~=i)&&(AdjMatrix(i,k)~=0)&&(AdjMatrix(j,k)~=0)
%                     %                         neighbornumber=neighbornumber+1;
%                     [x,y,value]=find(SparseAdjMatrix(k,:));
%                     lenk=sum(SparseAdjMatrix(k,:));%sum(SparseAdjMatrix(k,:)为k的邻居数量
%                     for q = 1:lenk%遍历邻居之间的连接
%                         for p = q:lenk
%                             if(y(q)~=y(p))&&(AdjMatrix(y(q),y(p))~=0)
%                                 neighbornumber=neighbornumber+GO_AdjMatrix(y(q),y(p));%统计共同邻居在网络中所存在的三角形个数。
%                             end
%                         end
%                     end
%                     %                     neighbornumber=neighbornumber-GO_AdjMatrix(i,j);
%                 end
%             end
%             %                         NS(i,j)=neighbornumber/min(sum(SparseAdjMatrix(i,:))-1 ,sum(SparseAdjMatrix(j,:))-1);
%             NS(i,j)=neighbornumber/degree(i);
%             %             NS(i,j)=neighbornumber/(degree(i)+degree(j));
%         end
%     end
% end
% SOECC = sum(NS,2); %对ECC的每行求和
% NSC=SOECC/max(SOECC);



%% 导入亚细胞定位数据
subdata='lacation1.txt';
DATAfile =subdata;
fid = fopen(DATAfile,'r'); %open the file
Df_s = textscan(fid,'%s%s%s%s%s%s%s'); %read file
fclose(fid); %close file, success 0, fail -1
protein=Df_s{1};
% sublocation = Df{4};  %关键蛋白质数目

weizhi='weizhi1.txt';
DATAfile =weizhi;
fid1 = fopen(DATAfile,'r'); %open the file
Df1 = textscan(fid1,'%s%d'); %read file
fclose(fid1); %close file, success 0, fail -1
sub=Df1{1};

number = length(protein);
for i = 1 : 6
    locate(:,i) = cellstr(Df_s{i+1});
end

%% 获取位置矩阵
Scount = zeros(number,1);% 统计各个蛋白质存在的亚细胞定位数
for i = 1 : number
    for j = 1 : 6
        for p = 1 : 11
            if isequal(locate(i,j),sub(p))
                Scount(i)=Scount(i)+1;
            end
        end
    end
end



%% 导入直系同源数据
allorthology='Nucleus_protein_allorthology.txt';
DATAfile =allorthology;
fid = fopen(DATAfile,'r'); %open the file
Df = textscan(fid,'%s%s%d%s'); %read file
fclose(fid); %close file, success 0, fail -1
protein=cat(2,Df{1},Df{2},Df{4});

PSO= zeros(number,1);
for i=1:number
    for j=1:5093
        if strcmp(Pro{i,1},protein{j,2})
            PSO(i)=((str2num(protein{j,3})+Scount(i))/(99+6));
            %                     PSO(i)=str2num(protein{j,3})/99;%效果稍差于PSO
            
            continue;
        end
    end
end


%% 计算得分并排序




% Esumcell = cell(1,11);
%
% parfor q = 1 : 11
score = zeros(number,11);

for p=1:11
    alpha =0.8;
    %     for i = 1:number
    % %         score(i,p) = alpha*NSC(i);
    %         score(i,p) = alpha*NSC(i)+(1-alpha)*PSO(i);
    % %         score(i,p) = NSC(i)*PSO(i);
    % %         score(i,p) = NSC(i)+PSO(i);
    %         %score(i,p) = (alpha*SO(i)+(1-alpha)*sub(i))*TP(i);
    %     end
    % bata = 0.5;
    a1 =(p-1)/100;
    for i = 1:number
        for j = 1 : number
            if NSC(i)+PSO(i)>NSC(j)+PSO(j) %满足弱一致性前提条件
                if ((NSC(i)> NSC(j)-a1) && (PSO(i) > PSO(j)- a1))
                    score(i,p) = score(i,p)+(alpha*(NSC(i)-NSC(j)+a1)+(1-alpha)*(PSO(i)-PSO(j)+a1));
                end
            end
        end
    end
end

%比较结果
ESpro = importdata('Essential_yeast.txt');
filter1 =[51,255,510,764,1019,1274];
filter =[100,200,300,400,500,600]; % 不同的输入数据, 数值不同
ESnum = zeros(6,11);
ESnum1 = zeros(6,11);
value2 = zeros(number,11);
inx1 = zeros(number,11);
params_0 = score;

for i=1:11
    [value2(:,i),inx1(:,i)] = sort(score(:,i),'descend'); %按分值按降序排列
end
%分别取降序排列的前51，255，510，764，1019，1274个蛋白质统计其中的关键蛋白质数目并存放在ESnum的第一列中
for j=1:11
    for i = 1:6
        f_num = filter(i);
        i_num = inx1(1:f_num,j);
        p_num = protein(inx1(1:filter(i),j),2);
        sum1 = 0;
        for x = 1:length(p_num)
            [bool,is_num]=ismember(p_num(x),ESpro);
            sum1=sum1+bool;
        end
        ESnum(i,j)=sum1;
        
        %ESnum(i,j) = sum(ismember(protein(inx(1:filter(i),j),2),ESpro));
    end
end


%



for j=1:11
    for i = 1:6
        f_num = filter1(i);
        i_num = inx1(1:f_num,j);
        %       p_num = protein(inx(1:filter1(i),j),2);
        p_num = Pro(inx1(1:filter1(i),j),1);
        sum1 = 0;
        for x = 1:length(p_num)
            [bool,is_num]=ismember(p_num(x),ESpro);
            sum1=sum1+bool;
        end
        ESnum1(i,j)=sum1;
        
        %ESnum(i,j) = sum(ismember(protein(inx(1:filter(i),j),2),ESpro));
    end
end
%      Esumcell{1,q}= ESnum;

% %  计算SON的Precision-Recall
% PR=zeros(number,11);
% for n=1:11
%     for i1 = 1:number
%         
%         
%         PR(i1,n) = sum(ismember(Pro(inx1(1:i1,n)),ESpro))/i1;
%         
%     end
% end
% %
% %
% %计算SON的Jackknife
% jk=zeros(600,11);
% for m=1:11
%     for w = 1:600
%         jk(w,m) = sum(ismember(Pro(inx1(1:w,m)),ESpro));
%     end
% end

% end


%  save GO_PCC_NSC_OS\result\GSCP_5093.mat;

