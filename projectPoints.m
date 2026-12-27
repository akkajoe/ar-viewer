function [px, depth] = projectPoints(PW, R, T, camParams)
% project 3D world points to 2D pixel locations (col, row)
% PW: 3xN world points
% R, T: external params, world to camera rotation (3x3) and translation (3x1)
%camParams: internal params [f cx cy k] (COLMAP SIMPLE_RADIAL order)
%px: 2xN pixel locations [col; row]
% depth 1xN distance along the camera's principle axis

%internal params
f = camParams(1); % focal length in pixels
cx = camParams(2); % principla point col
cy = camParams(3); % principal point row
k = camParams(4); % radial distortion

numPts = size(PW,2);
px = zeros(2, numPts);
depth = zeros(1, numPts);

for i = 1:numPts
    %world to camera, PC = R*PW + T
    PC = R*PW(:,i) + T;
    Xc = PC(1);
    Yc = PC(2);
    Zc = PC(3);
    depth(i) = Zc;

    % perspective projection divided by Z
    u = Xc/Zc;
    v = Yc/Zc;

    % radial distortion (COLMAP SimpleRadialCameraModel)
    r2 = u^2 + v^2;
    radial = k * r2;
    u = u + u * radial;
    v = v+v * radial;
    % film to pixel coords
    px(1, i) = f * u + cx; 
    px(2, i) = f * v + cy;
end
end


