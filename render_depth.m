function [cartesianDepth,radialDepth] = render_depth(showFigures)
% Project the closest visible samples into two depth maps in millimetres.
if nargin==0, showFigures=true; end
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
outDir = fullfile(scriptDir,'results');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

sampleAxis = -1000:999;
samplesPerAxis = numel(sampleAxis);
Q = [1 0 0 0; 0 -1 0 0; 0 0 -1 1200; 0 0 0 1];
sensorSize = 12.7;
f = 5;
W = 640;
H = 480;
K = [f*W/sensorSize 0 (W+1)/2; 0 f*H/sensorSize (H+1)/2; 0 0 1];

texturedCloud = zeros(samplesPerAxis^2,6);
cartesianDepth = inf(H,W);
radialDepth = inf(H,W);
stripWidth = 40;
for firstCol = 1:stripWidth:samplesPerAxis
    lastCol = min(firstCol+stripWidth-1,samplesPerAxis);
    [x,y] = meshgrid(sampleAxis(firstCol:lastCol),sampleAxis);
    x = x(:); y = y(:);
    z = (20*sin(x/200)).^2;
    a = (1000-y)/2000;
    cmy = [a.*(z<101), a.*(z>300), a.*(z>100 & z<301)];
    cam = (Q*[x.';y.';z.';ones(1,numel(x))]).';
    xyz = cam(:,1:3);
    ids = (firstCol-1)*samplesPerAxis + (1:numel(x));
    texturedCloud(ids,:) = [xyz 1-cmy];

    projected = (K*xyz.').';
    u = floor(projected(:,1)./projected(:,3)+0.5);
    v = floor(projected(:,2)./projected(:,3)+0.5);
    valid = xyz(:,3)>0 & u>=1 & u<=W & v>=1 & v<=H;
    localIds = find(valid);
    pixel = sub2ind([H W],v(valid),u(valid));
    Z = xyz(valid,3);
    R = sqrt(sum(xyz(valid,:).^2,2));
    stripZ = accumarray(pixel,Z,[H*W 1],@min,Inf);
    front = (Z == stripZ(pixel));
    firstHit = accumarray(pixel(front),localIds(front),[H*W 1],@min,Inf);
    wins = find(stripZ < cartesianDepth(:));

    rangeBySample = inf(numel(x),1);
    rangeBySample(localIds) = R;
    cartesianDepth(wins) = stripZ(wins);
    radialDepth(wins) = rangeBySample(firstHit(wins));
end


if showFigures
shown = 1:10:samplesPerAxis;
[displayRow,displayCol] = ndgrid(shown,shown);
displayIds = sub2ind([samplesPerAxis samplesPerAxis],displayRow(:),displayCol(:));
displayCloud = texturedCloud(displayIds,:);
cloudFig = figure('Name','Part I - Textured point cloud','Color','w', ...
    'Position',[80 90 950 700]);
ax = axes('Parent',cloudFig);
scatter3(ax,displayCloud(:,1),displayCloud(:,2),displayCloud(:,3), ...
    6,displayCloud(:,4:6),'filled');
axis(ax,'equal'); grid(ax,'on'); box(ax,'on');
xlim(ax,[-1000 1000]); ylim(ax,[-1000 1000]); zlim(ax,[700 1300]);
xticks(ax,-1000:500:1000); yticks(ax,-1000:500:1000); zticks(ax,800:200:1200);
xlabel(ax,'X_{cam1} (mm)'); ylabel(ax,'Y_{cam1} (mm)'); zlabel(ax,'Z_{cam1} (mm)');
set(ax,'Color',[0.93 0.94 0.95],'XColor','k','YColor','k','ZColor','k','FontSize',11);
title(ax,'Textured point cloud viewed from behind the sensor','Color','k');
camtarget(ax,[0 0 1000]); campos(ax,[-360 1250 -2500]);
camup(ax,[0 1 0]); if exist('camproj','file'), camproj(ax,'orthographic'); end
drawnow;
print(cloudFig,fullfile(outDir,'Fig1_Textured_Point_Cloud.png'),'-dpng','-r170');
if ~exist('OCTAVE_VERSION','builtin'), rotate3d(cloudFig,'on'); end

end
validPixels = isfinite(cartesianDepth);
assert(isequal(validPixels,isfinite(radialDepth)));
assert(all(radialDepth(validPixels)>=cartesianDepth(validPixels)));
assert(isequal(size(texturedCloud),[4000000 6]));
validZ = cartesianDepth(validPixels);
validR = radialDepth(validPixels);
cartesianGray = zeros(H,W);
radialGray = zeros(H,W);
cartesianGray(validPixels) = validZ/max(validZ);
radialGray(validPixels) = validR/max(validR);
saveDepth(showFigures,cartesianGray,'Part II - Cartesian depth',outDir,'Fig2_Cartesian_Depth.png');
saveDepth(showFigures,radialGray,'Part III - Radial depth',outDir,'Fig3_Radial_Depth.png');

fprintf('Cloud points: %d\n',size(texturedCloud,1));
fprintf('Finite pixels in each map: %d of %d\n',nnz(validPixels),W*H);
fprintf('Cartesian depth: %.4f to %.4f mm\n',min(validZ),max(validZ));
fprintf('Radial depth: %.4f to %.4f mm\n',min(validR),max(validR));
fprintf('At (row 241, col 321): Z = %.4f mm, r = %.4f mm\n',cartesianDepth(241,321),radialDepth(241,321));
fprintf('At (row 390, col 321): Z = %.4f mm, r = %.4f mm\n',cartesianDepth(390,321),radialDepth(390,321));
fprintf('Figures saved in %s\n',outDir);

end

function saveDepth(showFigures,grayMap,figureTitle,outDir,fileName)
    if showFigures
    figure('Name',figureTitle,'Color','w');
    imagesc(grayMap,[0 1]); axis image off; colormap(gray(256));
    title(figureTitle,'Color','k');
    bar = colorbar; ylabel(bar,'Depth / maximum finite depth');
    end
    imwrite(grayMap,fullfile(outDir,fileName));
end
