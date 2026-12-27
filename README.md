# Offline AR viewer

Places a virtual box on a pantry shelf in a set of 24 iPhone photos, so that it stays fixed to the shelf from every viewpoint. Built for the Honors Option of CMPEN 454 (Computer Vision) at Penn State, Fall 2026.

<p>
  <img src="overlays_final_output/overlay%201.png" width="32%">
  <img src="overlays_final_output/overlay%2012.png" width="32%">
  <img src="overlays_final_output/overlay%2015.png" width="32%">
</p>

## How it works

1. **Reconstruction.** COLMAP recovers the camera poses and a sparse point cloud from the photos (SIMPLE_RADIAL camera model). The text exports `cameras.txt`, `images.txt` and `points3D.txt` are the input to everything below.
2. **Plane fit.** My own RANSAC finds the dominant plane in the point cloud. The number of samples adapts as the inlier estimate improves (target confidence 0.99), and the result is refined with two rounds of least squares on the inliers.
3. **Local frame.** The plane normal becomes the local z axis, pointed toward the cameras, with x and y lying in the plane and the origin at the inlier centroid.
4. **Virtual box.** A box is defined in that local frame on z = 0 and mapped to world coordinates.
5. **Projection.** `projectPoints.m` takes each box corner through that image's extrinsics (R, T from the COLMAP quaternions), divides by depth, applies the radial distortion and maps to pixels with the intrinsics. Faces are drawn farthest first, and faces pointing away from the camera are skipped.

<p>
  <img src="CMPEN_HONORS_MEDIA/5_inliers.png" width="32%">
  <img src="CMPEN_HONORS_MEDIA/6_local_frame.png" width="32%">
  <img src="CMPEN_HONORS_MEDIA/8_cameras.png" width="32%">
</p>

*Left to right: plane inliers in red, the local frame and z = 0 grid, recovered camera centers.*

## Files

- `main.m`: plane fit, local frame, box, and the overlays for every image
- `projectPoints.m`: world-to-pixel projection with COLMAP's SIMPLE_RADIAL model
- `cameras.txt`, `images.txt`, `points3D.txt`: COLMAP reconstruction (text format)
- `overlays_final_output/`: the box rendered into all 24 images
- `CMPEN_HONORS_MEDIA/`: figures from each step

## Running it

Open the folder in MATLAB and run `main.m`. The plane fit and 3D figures run from `points3D.txt` alone. The overlays also need the original photos as JPGs in `HonorsProject_Dataset/jpg/`, which aren't included in this repo because of their size. `quat2rotm` needs the Robotics System Toolbox or Navigation Toolbox.
