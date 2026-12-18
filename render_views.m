function render_views(showFigures)
% Render a textured surface with several camera poses and focal lengths.
if nargin==0, showFigures=true; end
outDir = fileparts(mfilename('fullpath'));
if isempty(outDir), outDir = pwd;
end
outDir=fullfile(outDir,'results');
if ~exist(outDir,'dir'), mkdir(outDir); end
W = 640;
H = 480;
sensor = 12.7;
[x,y] = meshgrid(-1000:999,-1000:999);
z = (20*sin(x/200)).^2;
a = (1000-y)/2000;
C = a.*(z<101);
M = a.*(z>300);
Y = a.*(z>100 & z<301);
P = [x(:)'; y(:)'; z(:)'];
CMY = [C(:),M(:),Y(:)];
RGB = 1-CMY;

Qobj1_cam1 = [1 0 0 0;0 -1 0 0;0 0 -1 1200;0 0 0 1];
Qcam2_cam1 = [0 -0.866 0.5 -400;1 0 0 0;0 0.5 0.866 -600;0 0 0 1];
Qcam3_cam1 = [0.7071 0 -0.7071 800;0 1 0 0;0.7071 0 0.7071 -300;0 0 0 1];
Q = {Qobj1_cam1, Qcam2_cam1\Qobj1_cam1, Qcam3_cam1\Qobj1_cam1};

s = 1:20:2000;
if showFigures
figure('Name','Virtual scene validation');
subplot(1,3,1);
surf(x(s,s),y(s,s),z(s,s),reshape(RGB(sub2ind(size(x),repmat(s',1,numel(s)),repmat(s,numel(s),1)),:),numel(s),numel(s),3),'EdgeColor','none');
axis equal; xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)'); view(35,30); title('Textured surface');
subplot(1,3,2); plot(x(1,:),z(1,:)); axis([-1000 1000 0 450]); grid on; xlabel('x (mm)'); ylabel('z (mm)'); title('Side profile');
subplot(1,3,3); image([-1000 999],[-1000 999],reshape(RGB,2000,2000,3)); axis image; xlabel('x (mm)'); ylabel('y (mm)'); title('Object-frame texture');
end
focals = [5 5 3 8 5 5]; cams = [1 1 1 1 2 3];
names = {'IM_Rcam1_RGB_f5','IM_Rcam1_CMY_f5','IM_Rcam1_RGB_f3','IM_Rcam1_RGB_f8','IM_Rcam2_RGB_f5','IM_Rcam3_RGB_f5'};

for k = 1:6
    if k == 2, colors = CMY; else, colors = RGB; end
    [I,coverage] = renderCamera(P,colors,Q{cams(k)},focals(k),W,H,sensor);
    if showFigures
    figure('Name',names{k}); image(I); axis image off;
    title(strrep(names{k},'_','\_'));
    end
    imwrite(I,fullfile(outDir,[names{k},'.jpg']),'Quality',100);
    fprintf('%s: %dx%d, occupied pixels %.2f%%\n',names{k},W,H,100*coverage);
end

end

function [I,coverage] = renderCamera(P,colors,Q,f,W,H,sensor)
Pc = Q(1:3,1:3)*P + Q(1:3,4);
K = [f*W/sensor 0 (W+1)/2;0 f*H/sensor (H+1)/2;0 0 1];
h = K*Pc;
u = floor(h(1,:)./h(3,:)+0.5);
v = floor(h(2,:)./h(3,:)+0.5);
valid = Pc(3,:)>0 & u>=1 & u<=W & v>=1 & v<=H;
ids = find(valid); pix = v(valid)+(u(valid)-1)*H;
dep = Pc(3,valid);
zbuf = accumarray(pix',dep',[H*W 1],@min,Inf);
front = dep' == zbuf(pix);
chosen = accumarray(pix(front)',ids(front)',[H*W 1],@min,Inf);
occupied = isfinite(chosen); B = 0.5*ones(H*W,3);
B(occupied,:) = colors(chosen(occupied),:);
I = reshape(B,H,W,3); coverage = nnz(occupied)/(H*W);
assert(isequal(size(I),[H W 3]) && all(isfinite(I(:))) && all(I(:)>=0 & I(:)<=1));
end
