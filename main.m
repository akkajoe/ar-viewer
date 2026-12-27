fid = fopen("points3D.txt", "r");
col_array = textscan(fid, "%d %f %f %f %u8 %u8 %u8 %*[^\n]", "CommentStyle", "#");
rng(0); % set to 0 for reproducibility
fclose(fid);
ids = col_array{1};
X = col_array{2};
Y = col_array{3};
Z = col_array{4};
RGB = ([col_array{5} col_array{6} col_array{7}]);

%XYZ array
XYZ = [X Y Z];
M = size(XYZ, 1); % number of points
% % 3 random points for subset selection
% idx = randperm(M,3); % sampling without replacement
% P = XYZ(idx, :); % 3 x 3 each row is one point
% p1 = P(1, :);
% p2 = P(2, :);
% p3 = P(3, :);
% 
% % fitting a model to selected subset
% % general form of a 3D plane ax + by + cz + d = 0
% normal = cross(p2 - p1, p3 - p1); % [a, b, c]
% n = normal/ norm(normal); % right direction
% d = -dot(n, p1); % distance from origin to plane
% dist = abs(XYZ * n' + d); % for points that are not on that plane

%RANSAC loop
s = 3; %points per sample
p = 0.99; %desired probability of at least one clean sample
e = 0.9; % initial outlier fraction guess
N = ceil(log(1 - p)/log(1 - (1 - e)^s));

thresh = 0.2; %inlier distance threshold, tuned by inspection
bestCount = 0; % largest inlier count found so far
bestInliers = false(M, 1); % mask of best inlier set
sampleCount = 0; %number of samples drawn so far

while sampleCount < N
    sampleCount = sampleCount + 1;
    % select a minimal set of s = 3 points at random
    idx = randperm(M,s); % sampling without replacement
    P = XYZ(idx, :); % 3x3 each row is one point
    p1 = P(1,:);
    p2 = P(2,:);
    p3 = P(3,:);
    %fit plane ax + by + cz + d = 0 through the 3 points
    normal = cross(p2 - p1, p3 - p1); % [a, b, c] perpendicular to the plane
    n = normal /norm(normal); %unit
    d = -dot(n,p1); % plane offset so that p1 satisfies the eqn
    % count points close enough to this place
    dist = abs(XYZ * n' + d); % perpendicular dist of every point  to the plane
    inliers = dist < thresh;
    count = sum(inliers);
    %we keep it if it beats the best so far
    if count > bestCount
        bestCount = count;
        bestInliers = inliers;
        e = 1 - bestCount / M; % new outlier fraction estimate
        N = ceil(log(1-p)/log(1 - (1 - e)^s)); % samples needed for confidence p[
    end
end

% after RANSAC we perform least squares fit on inliers
% we also recompute inliers and refit if need be
for pass = 1:2 % 1) improve initial estimate with LSE over all inliers
    % 2) find inliers wrt LS line and compute LS one more time
    % least squares fit on RANSAC inliers
    inlierPts = XYZ(bestInliers, :);
    numInliers = size(inlierPts, 1);
    centroid = mean(inlierPts, 1);

    % least squares minimize E = sum (a*x + b*y + c - z)^2 wrt a, b, c
    A = [inlierPts(:,1), inlierPts(:, 2), ones(numInliers, 1)];
    z = inlierPts(:, 3);
    coeffs = (A'*A)\(A' * z); % solve dE/da = dE/db = dE/dc = 0
    %convert z = ax + by + c to n*X + d = 0 form
    normal = [coeffs(1), coeffs(2), -1];
    n = normal / norm(normal);
    d = coeffs(3)/norm(normal);
    if pass == 1
        bestInliers = abs(XYZ * n' + d) < thresh; % recompute inliers wrt LS plane
    end
end

fprintf("samples obtained: %d, final N: %d\n", sampleCount, N);
fprintf("inliers: %d/%d, outlier fraction e = %.3f\n", sum(bestInliers), M, 1 - sum(bestInliers)/M);

%display point cloud with dominant plane and inliers highlighted
figure
plot3(XYZ(~bestInliers, 1), XYZ(~bestInliers,2), XYZ(~bestInliers, 3), '.', 'Color', [0.6 0.6 0.6],'MarkerSize', 4) % outliers in gray
hold on
plot3(inlierPts(:,1), inlierPts(:,2), inlierPts(:,3), 'r.', 'MarkerSize', 6) %inliers in red
axis equal
grid on
xlabel('X');
ylabel('Y');
zlabel('Z');
title("Local frame: x(green), y(cyan), z(magenta), z = 0 grid (yellow)")
rotate3d on

% determine local coordinate system where the dominant plane is z = 0
C = centroid'; % local origin is the middle of the inliers in scene coords 3x1
Zhat = n'; % local z axis is the plane normal
if dot(Zhat, -C) < 0 % point Zhat toward the cameras
    Zhat = -Zhat;
end

%local x and y axis lie in the plane
Xhat = cross([0; 1; 0], Zhat); %perpendicualr to Zhat so it lies in the plane
Xhat = Xhat / norm(Xhat);
Yhat = cross(Zhat, Xhat); 
R = [Xhat'; Yhat'; Zhat';]; % local axes in world coords

%world to local: PC = R* (PW - C)
%local to world: PW = R' * PC + C (R^-1 = R^T)

%draw a grid on local z = 0 mapped to scene coords with PW = R' * PC +C
for k = -5:5
    lineA = R' * [k, k; -5, 5; 0, 0] + C;
    lineB = R' * [-5, 5; k, k; 0, 0] + C;
    plot3(lineA(1,:), lineA(2,:), lineA(3,:), 'y-')
    plot3(lineB(1,:), lineB(2,:), lineB(3,:), 'y-')
end

%draw local axes
L = 5;
quiver3(C(1), C(2), C(3), L*Xhat(1), L*Xhat(2), L*Xhat(3), 'g', 'Linewidth', 2)
quiver3(C(1), C(2), C(3), L*Yhat(1), L*Yhat(2), L*Yhat(3), 'c', 'Linewidth', 2)
quiver3(C(1), C(2), C(3), L*Zhat(1), L*Zhat(2), L*Zhat(3), 'm', 'Linewidth', 2)

% virtual box on the local z = 0 plane, centered at x = 0, y = 0, z = 0
w = 1; % box size along local x
dpt = 1; % box size along local y (d is already the plane offset)
h = 1; % box height along local z, toward the cameras
 % 8 corners in local coords
 %p1-p4: bottom face (z = 0)
 % p5-p8: top face (z = h)
 p1L = [-w/2; -dpt/2;0];
 p2L = [w/2; -dpt/2; 0];
 p3L = [w/2; dpt/2; 0];
 p4L = [-w/2; dpt/2; 0];
 p5L = [-w/2; -dpt/2;h];
 p6L = [w/2; -dpt/2; h];
 p7L = [w/2; dpt/2; h];
 p8L = [-w/2; dpt/2; h];

 %convert each corner to scene coords
 % PW = R' * PC + C
 p1 = R' * p1L + C;
 p2 = R' * p2L + C;
 p3= R' * p3L + C;
 p4 = R' * p4L + C;
 p5 = R' * p5L + C;
 p6 = R' * p6L + C;
 p7= R' * p7L + C;
 p8 = R' * p8L + C;

 %bottom face (p1 p2 p3 p4)
 x = [p1(1) p2(1) p3(1) p4(1)];
 y = [p1(2) p2(2) p3(2) p4(2)];
 z = [p1(3) p2(3) p3(3) p4(3)];
 fill3(x,y,z,1);

 %top face (p5 p6 p7 p8)
 x = [p5(1) p6(1) p7(1) p8(1)];
 y = [p5(2) p6(2) p7(2) p8(2)];
 z = [p5(3) p6(3) p7(3) p8(3)];
 fill3(x,y,z,2);

 %side face (p2 p6 p7 p3)
 x = [p2(1) p6(1) p7(1) p3(1)];
 y = [p2(2) p6(2) p7(2) p3(2)];
 z = [p2(3) p6(3) p7(3) p3(3)];
 fill3(x,y,z,3);

 %side face (p3 p4 p8 p7)
 x = [p3(1) p4(1) p8(1) p7(1)];
 y = [p3(2) p4(2) p8(2) p7(2)];
 z = [p3(3) p4(3) p8(3) p7(3)];
 fill3(x,y,z,4);

 %side face (p2 p6 p5 p1)
 x = [p2(1) p6(1) p5(1) p1(1)];
 y = [p2(2) p6(2) p5(2) p1(2)];
 z = [p2(3) p6(3) p5(3) p1(3)];
 fill3(x,y,z,5);

 %side face (p1 p4 p8 p5)
 x = [p1(1) p4(1) p8(1) p5(1)];
 y = [p1(2) p4(2) p8(2) p5(2)];
 z = [p1(3) p4(3) p8(3) p5(3)];
 fill3(x,y,z,6);

 title("Virtual box on the dominant plane")

 %8 read internal (cameras.txt) and external (images.txt) camera params
 % internal parameters: CAMERA_ID MODEL WIDTH HEIGHT PARAMS[]
 camLines = readlines("cameras.txt");
 camLines = camLines(~startsWith(camLines, "#") & camLines ~= ""); % drop comments and blank lines
 parts = split(camLines(1));
 camModel = parts(2);
 imgWidth = str2double(parts(3));
 imgHeight = str2double(parts(4));
 camParams = str2double(parts(5:end)); %SIMPLE_RADIAL [f; cx; cy; k]
 fprintf("camera model: %s, %d x %d, params: %s\n", camModel, imgWidth, imgHeight, mat2str(camParams', 6));

 %image.txt
 %two lines per image
 % line1 IMAGE_ID, QW, QX, QY, QZ, TX, TY, TZ, CAMERA_ID, NAME
 %line 2: POINTS2D[] as (X, Y, POINTS3D_ID)
 imgLines = readlines("images.txt");
 imgLines = imgLines(~startsWith(imgLines, "#"));
 imgInfo = imgLines(1:2:end); % first line of each pair
 imgInfo = imgInfo(imgInfo ~=""); % drop trailing blank line at the end of the line
 numImgs = numel(imgInfo);
 imgNames = strings(numImgs, 1);
 Rcam = zeros(3,3, numImgs);
 Tcam = zeros(3, numImgs);
 Ccam = zeros(3, numImgs);

 for k = 1:numImgs
     parts = split(imgInfo(k));
     %projection from world to the camera coordinate system
     q = str2double(parts(2:5))'; %[QW QX QY QZ] % Hamilton convention
     Tcam(:, k) = str2double(parts(6:8)); %[TX;TY;TZ]
     Rcam(:,:,k) = quat2rotm(q);
     % camera center are given by -R^t * T
     Ccam(:, k) = -Rcam(:,:,k)' * Tcam(:,k);
     imgNames(k) = parts(10); %NAME
 end

 fprintf("extrinsics for image1 (%s):\n", imgNames(1));
 disp("R = "); 
 disp(Rcam(:,:,1))
 disp("T = "); 
 disp(Tcam(:,1)')
 disp("camera center C = -R'T= "); 
 disp(Ccam(:,1)')

 fprintf("read %d image poses\n", numImgs);

 %show camera centers in 3D plit
 plot3(Ccam(1,:), Ccam(2,:), Ccam(3,:), "wo", "MarkerSize", 6, "MarkerFaceColor", "w")

%project the 8 box corners into img 1
boxCorners = [p1 p2 p3 p4 p5 p6 p7 p8]; % 3x8 scene coords
[px, depth] = projectPoints(boxCorners, Rcam(:,:,1), Tcam(:,1), camParams);
fprintf("Image 1 (%s): box corners at\n", imgNames(1));
disp(round(px));
fprintf("depths: %s\n", mat2str(depth, 3));

imgFolder = "HonorsProject_Dataset/jpg"; %folder holding the photos given to COLMAP
outDir = "overlays";
if ~isfolder(outDir), mkdir(outDir);
end

faces = [1 2 3 4; % bottom (z = 0)
  5 6 7 8; %top (z =h)
  1 2 6 5; % side at y = -dpt/2
  2 3 7 6; %side at x = +w/2
  3 4 8 7; % side at y = +dpt/2
  4 1 5 8; % side at x = -w/2
  ];

faceColors = [ 0 0 1; %bottom blue
  0 0 1; % top blue
  1 0 0; %side red
  0 1 0; % side green
  1 0 0 ; %side red
  0 1 0; %side green
];

% reproject COLMAP points into image 1
I1 = imread(fullfile(imgFolder, replace(imgNames(1), ".HEIC", ".jpg")));
[pxPts, dPts] = projectPoints(XYZ', Rcam(:,:,1),Tcam(:,1), camParams);
vis = dPts > 0; % kepp only points in front of the camera 
figure;
imshow(I1);
hold on
plot(pxPts(1,vis), pxPts(2, vis), 'g.', 'MarkerSize', 3)
plot(pxPts(1, vis & bestInliers'), pxPts(2, vis & bestInliers'), 'r.', 'MarkerSize',3)
title("Reprojected points (green), plane inliers(red): " + imgNames(1), 'Interpreter','none')

% box overlay in every image
for k = 1:numImgs
    I = imread(fullfile(imgFolder, replace(imgNames(k), ".HEIC", ".jpg")));
    [px, depth] = projectPoints(boxCorners, Rcam(:,:,k), Tcam(:,k), camParams);
    if any(depth <=0)
        fprintf("skipping %s box behind camera\n", imgNames(k));
        continue
    end
    % sort faces by their closest corner, draw farthest first
    faceDepth = min(depth(faces), [], 2);
    [sortedDepth, order] = sort(faceDepth, 'descend');
    fig = figure('Visible', 'off');
    imshow(I);
    hold on
    boxCenter = mean(boxCorners, 2);
    for j = order'
        % order' makes it a row so the for loop takes one face index at a
        % time
        %the 4 corner numbers of face j
        idx = faces(j,:);
        faceCenter = mean(boxCorners(:,idx), 2);
        %outward direction of this face, from the box center through the
        %face ceneter
        outward = faceCenter - boxCenter;
        %direction from the face toward cam k
        toCam = Ccam(:, k) - faceCenter;
        %skip faces pointing away from the camera (back faces)
        if dot(outward, toCam) <=0
            continue
        end
        fill(px(1,idx), px(2, idx), faceColors(j, :), 'EdgeColor','k', 'LineWidth', 1.5);
    end
    title(imgNames(k), 'Interpreter', 'none')
    exportgraphics(gca, fullfile(outDir, "overlay " + k + ".png"));
    close(fig)
end
