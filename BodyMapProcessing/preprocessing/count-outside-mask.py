"""Stands in for FastSurfer's recon_surf/count_outside_mask.py. run-long-fastsurfer.sh mounts it over that file.

Usage: count-outside-mask.py SEGMENTATION MASK

FastSurfer 2.6.1 removes the labels outside the brain mask, but not those of the corpus callosum. Its surface
script then counts the labels outside the mask, and stops if there are any. This removes the callosum outside
the mask first. Then it prints the number of other labels outside the mask, so FastSurfer still stops for those.
"""
import sys

import nibabel as nib
import numpy as np

path, mask_path = sys.argv[1:]
image, mask = nib.load(path), nib.load(mask_path)
if image.shape[:3] != mask.shape[:3] or not np.allclose(image.affine, mask.affine, atol=1e-4):
    print(f'{mask_path} and {path} are not on the same voxel grid.')
    sys.exit(1)
seg = np.asanyarray(image.dataobj)
outside = (seg > 0) & (np.asanyarray(mask.dataobj) == 0)
callosum = outside & np.isin(seg, range(251, 256))
if callosum.any():
    nib.save(nib.MGHImage(np.where(callosum, 0, seg).astype(seg.dtype), image.affine, image.header), path)
print(np.count_nonzero(outside & ~callosum))
