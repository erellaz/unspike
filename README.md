# Unspike for PixInsight
[![DOI](https://zenodo.org/badge/github/1495538479.svg)](https://doi.org/10.5281/zenodo.25168475)  
Removes the diffraction spikes of stars from calibrated frames, before registration. It also works on stacked masters.

![Before and after: the 8 brightest stars of a Red master, with and without their spikes](Unspike_before_after_Red.gif)

The 8 brightest stars of a Red master, before and after Unspike 0.5, with *Work harder on the brightest stars* ticked.
Same stretch in both images. [Open the animation](Unspike_before_after_Red.gif).

Unspike measures the spikes in each image: how many arms (4 or 6), at what angle, how wide and how bright. Then it
subtracts them from each star. You do not have to enter anything about your telescope.

## Install

1. Copy `Unspike.js` and `Unspike.xsgn` into a folder of your choice.
2. In PixInsight: **Script › Feature Scripts… › Add**, select that folder, then **Done**.
3. The script is now in **Script › BlackRig › Unspike**.

OR, for auto update:

The URL to use for the PixInsight scripts automatic upload:

https://raw.githubusercontent.com/erellaz/SatelliteTrailRemover/refs/heads/main/updates/
Note 1: the url for PixInsight updates must have a trailing slash to work (if the url is copied into a forum or a web page, those editors may automatically drop the trailing slash).

Note 2: if you try to access the second url via a browser you get a 404 error, this is an expected behavior, the same as with all other PixInsight scripts installed or updated via url.

Note 3: a script that goes into Model Builder (so the script that integrates into WBPP) cannot be signed: Signing needs a #feature-id line, while the builder explicitly forbids to have one. So all Pipeline builder scripts will show a warning “no valid signature”. The interactive scripts, however, are signed with my developer ID.

1, 2 and 3 are well documented problems all PixInsight developers have to contend with. It is up to the PixInsight Development Team to do something about it. The alternative is to copy the scripts from the GitHub repo directly (first link), but then you lose the automatic updates functionality.

## Use

- **Open images:** open calibrated light frames or a master, run Unspike, select them and press **Execute**. Ctrl+Z
  undoes it. Tick *Show the removed spikes* to see what was taken out.
- **A whole folder:** tick the batch option and choose the folder. The results are new files with the suffix `_us`; your
  originals are kept.
- **In WBPP:** use `BlackRig_WBPP.js` and WBPPSteps, from the DebandDesat package.

Use mono or debayered images, not raw colour mosaics.

## Good to know

- The saturated cores and the halos of the stars are left alone.
- Next to the very brightest star, a little too much light can be removed along the arms.
- The effect on star photometry has not been measured: use the original frames for photometry.

The full guide, with the method and every setting, is `Unspike_how_it_works.docx`.

Version 0.5 · Author: Erellaz · License: MIT (see `LICENSE`)
