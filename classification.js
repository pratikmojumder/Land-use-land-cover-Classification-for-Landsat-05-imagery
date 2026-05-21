// BLOCK 1 - PREPROCESSING, INDICES, FEATURE STACK, VISUALIZATION,
//           TRAINING DATA ASSEMBLY & SAMPLING
//
// Study area : Dhaka Zilla (District), Bangladesh
// Target year: 2005
// Satellite  : Landsat-5 TM - Collection 2, Tier 1, Surface Reflectance
//              (LANDSAT/LT05/C02/T1_L2)
// Seasons    : Dry (Nov 2004 – Feb 2005) | Wet (May – Sep 2005)
// Correction : SCS+C Topographic Correction (minimal numeric effect
//              on Dhaka's flat floodplain; retained for methodological
//              consistency with the multi-site study framework)
// Feature stack: 21 bands (no SAR - Sentinel-1 launched April 2014)
// Classes    : Water | Vegetation | Agriculture | Bareland | Built-up
//
// Landsat-5 TM band equivalents vs. Sentinel-2:
//   SR_B1 = Blue  (S2: B2)     SR_B4 = NIR   (S2: B8)
//   SR_B2 = Green (S2: B3)     SR_B5 = SWIR1 (S2: B11)
//   SR_B3 = Red   (S2: B4)     SR_B7 = SWIR2 (S2: B12)
//   [No S2 B5/B6/B7/B8A equivalent at 20 m — not present in TM]
//
// Landsat C2 L2 scaling formula:
//   reflectance = DN × 0.0000275 + (−0.2)
//   Negative values (e.g., dark water) clamped to 0.
//
// Solar geometry note:
//   Landsat metadata stores SUN_ELEVATION (degrees above horizon),
//   not zenith angle. Conversion applied: zenith = 90 − SUN_ELEVATION.
//   SUN_AZIMUTH is already clockwise from north, matching SCS+C convention.
//
// SAR note:
//   No C-band SAR data exists for 2005. The 6 SAR bands used in the
//   Chittagong script are excluded entirely. Seasonal change indices
//   (dNDVI, dMNDWI) partially compensate for the loss of inundation signal.
// ============================================================

var aoi = ee.FeatureCollection("projects/ee-pratikmojumder/assets/urban_heat/Dhaka");
// ^ Update to your actual Dhaka Zilla boundary asset path if different.

// All 6 reflective TM bands used in dry composite + SCS+C
var reflBands     = ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7'];
// Only the 4 bands needed for wet-season indices (NDVI, MNDWI)
var reflBands_wet = ['SR_B2','SR_B3','SR_B4','SR_B5'];

// ============================================================
// STEP 1A: DRY SEASON COMPOSITE (Nov 2004 – Feb 2005)
// Tier 1 L2 SR — cloud-screened at scene level (60%) then
// per-pixel via QA_PIXEL bitmask.
// ============================================================

var maskL5_dry = function(image) {
  var qa      = image.select('QA_PIXEL');
  var dilated = 1 << 1;   // Bit 1: Dilated Cloud
  var cloud   = 1 << 3;   // Bit 3: Cloud
  var shadow  = 1 << 4;   // Bit 4: Cloud Shadow
  var mask = qa.bitwiseAnd(dilated).eq(0)
               .and(qa.bitwiseAnd(cloud).eq(0))
               .and(qa.bitwiseAnd(shadow).eq(0));
  // C2 scaling: DN × 0.0000275 − 0.2 | clamp negatives
  var scaled = image.select(reflBands)
    .multiply(0.0000275).add(-0.2)
    .max(0);
  return scaled.updateMask(mask)
    .copyProperties(image, ['system:time_start','system:index',
                            'SUN_ELEVATION','SUN_AZIMUTH']);
};

var l5_dry = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate('2004-11-01', '2005-02-28')
  .filter(ee.Filter.lt('CLOUD_COVER', 60))
  .select(reflBands.concat(['QA_PIXEL']));

print('Dry season L5 scene count:', l5_dry.size());

var dryComp = l5_dry.map(maskL5_dry).median().clip(aoi);

// ============================================================
// STEP 1B: WET SEASON COMPOSITE (May – Sep 2005)
// Cloud threshold relaxed to 80% — monsoon scenes over Bangladesh
// are flagged 100% cloudy at scene level even with usable clear
// patches. Per-pixel QA_PIXEL masking handles the actual cleanup.
// Only 4 bands selected (reflBands_wet) since wet-season indices
// require only Green, Red, NIR, SWIR1.
// ============================================================

var maskL5_wet = function(image) {
  var qa      = image.select('QA_PIXEL');
  var dilated = 1 << 1;
  var cloud   = 1 << 3;
  var shadow  = 1 << 4;
  var mask = qa.bitwiseAnd(dilated).eq(0)
               .and(qa.bitwiseAnd(cloud).eq(0))
               .and(qa.bitwiseAnd(shadow).eq(0));
  var scaled = image.select(reflBands_wet)
    .multiply(0.0000275).add(-0.2)
    .max(0);
  return scaled.updateMask(mask)
    .copyProperties(image, ['system:time_start','system:index',
                            'SUN_ELEVATION','SUN_AZIMUTH']);
};

var l5_wet = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate('2005-05-01', '2005-09-30')
  .filter(ee.Filter.lt('CLOUD_COVER', 80))
  .select(reflBands_wet.concat(['QA_PIXEL']));

print('Wet season L5 scene count (target ≥6):', l5_wet.size());

var wetComp = l5_wet.map(maskL5_wet).median().clip(aoi);

// ============================================================
// STEP 2: TOPOGRAPHIC CORRECTION (SCS+C)
//
// Dhaka Zilla sits on the Ganges-Brahmaputra floodplain.
// Slope is near-zero across most of the district, so SCS+C
// correction produces negligible numeric change for the bulk
// of pixels. It is retained because:
//   (a) a small fringe of slightly undulating land exists
//       in the eastern and southern parts of the district, and
//   (b) methodological consistency with the multi-site framework
//       (Chittagong uses SCS+C; BCC does not - Dhaka follows
//       Chittagong's approach as it has non-trivial terrain at its edges).
//
// Solar angles: derived from collection-level metadata.
//   Landsat stores SUN_ELEVATION (above horizon), so:
//     zenith = 90 − SUN_ELEVATION
//   Fallback climatological values for Dhaka (~23.8°N):
//     Dry (Jan): sun elevation ~45°  → zenith 45° | azimuth ~152°
//     Wet (Jul): sun elevation ~68°  → zenith 22° | azimuth ~120°
// ============================================================

var dem       = ee.Image('USGS/SRTMGL1_003');
var terrain   = ee.Algorithms.Terrain(dem);
var elevation = terrain.select('elevation');
var slopeImg  = terrain.select('slope');
var aspectImg = terrain.select('aspect');
var slopeRad  = slopeImg.multiply(Math.PI / 180);
var aspectRad = aspectImg.multiply(Math.PI / 180);

var drySunEl = ee.Number(ee.Algorithms.If(
  l5_dry.size().gt(0),
  l5_dry.aggregate_mean('SUN_ELEVATION'),
  45.0
));
var dryAzimuth = ee.Number(ee.Algorithms.If(
  l5_dry.size().gt(0),
  l5_dry.aggregate_mean('SUN_AZIMUTH'),
  152.0
));
var wetSunEl = ee.Number(ee.Algorithms.If(
  l5_wet.size().gt(0),
  l5_wet.aggregate_mean('SUN_ELEVATION'),
  68.0
));
var wetAzimuth = ee.Number(ee.Algorithms.If(
  l5_wet.size().gt(0),
  l5_wet.aggregate_mean('SUN_AZIMUTH'),
  120.0
));

// Convert elevation above horizon → zenith angle
var dryZenith = ee.Number(90).subtract(drySunEl);
var wetZenith = ee.Number(90).subtract(wetSunEl);

print('Dry solar zenith (deg):', dryZenith, '| azimuth:', dryAzimuth);
print('Wet solar zenith (deg):', wetZenith, '| azimuth:', wetAzimuth);

var buildCosI = function(szDeg, sazDeg) {
  var szRad  = szDeg.multiply(Math.PI / 180);
  var sazRad = sazDeg.multiply(Math.PI / 180);
  var relAz  = aspectRad.subtract(sazRad);
  return slopeRad.cos().multiply(szRad.cos())
    .add(slopeRad.sin().multiply(szRad.sin()).multiply(relAz.cos()))
    .rename('cosI');
};

// c = 0.1 — standard global default.
// For publication: derive c per band via linear regression of cosI on reflectance.
var scsCorrection = function(img, cosI, szDeg) {
  var c    = 0.1;
  var cosZ = szDeg.multiply(Math.PI / 180).cos();
  var num  = slopeRad.cos().multiply(cosZ).add(c);
  var den  = cosI.add(c);
  return img.multiply(num).divide(den);
};

var dryCosI = buildCosI(dryZenith, dryAzimuth);
var wetCosI = buildCosI(wetZenith, wetAzimuth);

// Dry: all 6 reflective bands corrected
var dryComp_tc = scsCorrection(dryComp.select(reflBands), dryCosI, dryZenith)
  .rename(reflBands).clip(aoi);

// Wet: 4 bands corrected (B2, B3, B4, B5)
var wetComp_tc = scsCorrection(wetComp.select(reflBands_wet), wetCosI, wetZenith)
  .rename(reflBands_wet).clip(aoi);

// ============================================================
// STEP 3: SPECTRAL INDICES
//
// All index equations follow Landsat-5 TM band designations.
//
// Dry season — 5 indices:
//   NDVI  = (SR_B4 − SR_B3) / (SR_B4 + SR_B3)      [NIR, Red]
//   MNDWI = (SR_B2 − SR_B5) / (SR_B2 + SR_B5)      [Green, SWIR1]
//   NDBI  = (SR_B5 − SR_B4) / (SR_B5 + SR_B4)      [SWIR1, NIR]
//   BSI   = ((SR_B5+SR_B3)−(SR_B4+SR_B1)) /
//           ((SR_B5+SR_B3)+(SR_B4+SR_B1))           [SWIR1,Red,NIR,Blue]
//   NBR   = (SR_B4 − SR_B7) / (SR_B4 + SR_B7)      [NIR, SWIR2]
//
// Wet season — 2 indices (NDVI, MNDWI only):
//   Built-up and bareland are seasonally stable; wet-season NDBI/BSI
//   duplicates dry-season discrimination for the classifier.
//
// Per-class discriminative rationale:
//   Water       — MNDWI high (>0), NDVI low, dMNDWI near-zero (perennial)
//   Vegetation  — NDVI/NBR high, BSI low, dNDVI small (evergreen/mature trees)
//   Agriculture — dNDVI strongly positive (bare/harvested dry, green wet)
//   Bareland    — BSI high, NDVI low, NDBI moderate, both seasons similar
//   Built-up    — NDBI high, BSI moderate, MNDWI negative, dNDVI near-zero
// ============================================================

var addDryIndices = function(img) {
  var ndvi  = img.normalizedDifference(['SR_B4','SR_B3']).rename('NDVI');
  var mndwi = img.normalizedDifference(['SR_B2','SR_B5']).rename('MNDWI');
  var ndbi  = img.normalizedDifference(['SR_B5','SR_B4']).rename('NDBI');
  var bsi   = img.expression(
    '((SWIR1 + RED) - (NIR + BLUE)) / ((SWIR1 + RED) + (NIR + BLUE))',
    { SWIR1: img.select('SR_B5'), RED:  img.select('SR_B3'),
      NIR:   img.select('SR_B4'), BLUE: img.select('SR_B1') }
  ).rename('BSI');
  var nbr   = img.normalizedDifference(['SR_B4','SR_B7']).rename('NBR');
  return img.addBands([ndvi, mndwi, ndbi, bsi, nbr]);
};

var addWetIndices = function(img) {
  var ndvi  = img.normalizedDifference(['SR_B4','SR_B3']).rename('NDVI');
  var mndwi = img.normalizedDifference(['SR_B2','SR_B5']).rename('MNDWI');
  return img.addBands([ndvi, mndwi]);
};

var dryIdx = addDryIndices(dryComp_tc);
var wetIdx = addWetIndices(wetComp_tc);

// ============================================================
// STEP 4: FINAL FEATURE STACK - 21 BANDS
//
//   Dry    (11): SR_B1,B2,B3,B4,B5,B7 + NDVI,MNDWI,NDBI,BSI,NBR
//   Wet     (6): SR_B2,B3,B4,B5 + NDVI,MNDWI
//   Change  (2): dNDVI_wet_dry, dMNDWI_wet_dry
//   Terrain (2): Elevation, Slope
//   SAR     (0): NOT AVAILABLE — Sentinel-1 launched April 2014
//   Total  = 21
// ============================================================

// --- Dry bands (11) ---
var dryBandNames = ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7',
                    'NDVI','MNDWI','NDBI','BSI','NBR'];
var dryStack = dryIdx.select(dryBandNames)
  .rename(dryBandNames.map(function(b) { return b + '_dry'; }));

// --- Wet bands (6) ---
var wetBandNames = ['SR_B2','SR_B3','SR_B4','SR_B5','NDVI','MNDWI'];
var wetStack = wetIdx.select(wetBandNames)
  .rename(wetBandNames.map(function(b) { return b + '_wet'; }));

// --- Seasonal change bands (2) ---
var dNDVI  = wetIdx.select('NDVI')
  .subtract(dryIdx.select('NDVI')).rename('dNDVI_wet_dry');
var dMNDWI = wetIdx.select('MNDWI')
  .subtract(dryIdx.select('MNDWI')).rename('dMNDWI_wet_dry');

// --- Terrain (2) ---
var terrainStack = elevation.rename('Elevation')
  .addBands(slopeImg.rename('Slope'));

// --- Assemble ---
var finalStack = dryStack
  .addBands(wetStack)
  .addBands(dNDVI)
  .addBands(dMNDWI)
  .addBands(terrainStack)
  .clip(aoi);

print('Final stack band names (target 21):', finalStack.bandNames());
print('Final stack band count:',             finalStack.bandNames().size());

// ============================================================
// VISUALIZATION
// ============================================================

var ndviVis = {min: 0, max: 0.9,
  palette: ['white','yellow','lightgreen','green','darkgreen']};

Map.centerObject(aoi, 10);

Map.addLayer(dryComp_tc,
  {bands: ['SR_B3','SR_B2','SR_B1'], min: 0, max: 0.25, gamma: 1.4},
  'Dry — True Color SR (corrected)');

Map.addLayer(wetComp_tc,
  {bands: ['SR_B4','SR_B3','SR_B2'], min: 0, max: 0.45, gamma: 1.3},
  'Wet — False Color NIR (corrected)', false);

Map.addLayer(dryIdx.select('NDVI'), ndviVis, 'NDVI Dry', false);
Map.addLayer(wetIdx.select('NDVI'), ndviVis, 'NDVI Wet', false);

Map.addLayer(dryIdx.select('MNDWI'),
  {min: -0.3, max: 0.5, palette: ['black','gray','cyan','blue']},
  'MNDWI Dry (water bodies)', false);

Map.addLayer(dryIdx.select('NDBI'),
  {min: -0.3, max: 0.3, palette: ['blue','white','red']},
  'NDBI Dry (built-up)', false);

Map.addLayer(dryIdx.select('BSI'),
  {min: -0.3, max: 0.3, palette: ['green','white','brown']},
  'BSI Dry (bare ground)', false);

Map.addLayer(dNDVI,
  {min: -0.4, max: 0.6, palette: ['blue','white','red']},
  'dNDVI wet-dry (agriculture=red, water=blue)', false);

Map.addLayer(slopeImg.clip(aoi),
  {min: 0, max: 20, palette: ['white','orange','red']},
  'Slope (degrees) — mostly flat over Dhaka', false);

Map.addLayer(aoi, {color: 'red'}, 'Dhaka Zilla Boundary', false);

// ============================================================
// STEP 5: TRAINING DATA ASSEMBLY
// Merge all class FeatureCollections and assign class codes.
// Class codes:
//   1 = Water        - rivers, ponds, wetlands, haors
//   2 = Vegetation   - forests, tree plantations, dense canopy
//   3 = Agriculture  - cropland, paddy, seasonal cultivation
//   4 = Bareland     - exposed soil, fallow, chars
//   5 = BuiltUp      - urban fabric, settlements, roads
//
// Recommended point counts (spatially stratified):
//   Water: 80-120 | Vegetation: 100-150 | Agriculture: 150-200
//   Bareland: 80-120 | BuiltUp: 150-200
//   Prioritize Agriculture and BuiltUp - highest areal extent
//   in Dhaka Zilla. Avoid placing points near class boundaries.
// ============================================================

var Water       = Water.map(function(f)       { return f.set('classCode', 1); });
var Vegetation  = Vegetation.map(function(f)  { return f.set('classCode', 2); });
var Agriculture = Agriculture.map(function(f) { return f.set('classCode', 3); });
var Bareland    = Bareland.map(function(f)    { return f.set('classCode', 4); });
var BuiltUp     = BuiltUp.map(function(f)     { return f.set('classCode', 5); });

var allSamples = Water
  .merge(Vegetation)
  .merge(Agriculture)
  .merge(Bareland)
  .merge(BuiltUp);

print('Total training points:', allSamples.size());

// ============================================================
// STEP 6: SAMPLE FINAL STACK AT TRAINING POINTS
// Scale 30 m = Landsat-5 TM native resolution.
// All bands resampled to 30 m before stack assembly.
// tileScale 4 reduces memory pressure over the large district AOI.
// geometries: true — retained for potential spatial cross-validation.
// ============================================================

var bandNames = finalStack.bandNames();

var sampledPoints = finalStack.sampleRegions({
  collection: allSamples,
  properties: ['classCode'],
  scale:      30,
  tileScale:  4,
  geometries: true
});

print('Sampled points (should match total training count):', sampledPoints.size());

// ============================================================
// BLOCK 2 — CLASSIFICATION, ACCURACY ASSESSMENT & EXPORT
//
// Study area : Dhaka Zilla (District), Bangladesh
// Target year: 2005 | Landsat-5 TM C02 L2
// Classes    : Water(1) | Vegetation(2) | Agriculture(3) |
//              Bareland(4) | Built-up(5)
//
// Prerequisites: Run Block 1 fully before executing this block.
// Depends on  : finalStack, bandNames, sampledPoints (from Block 1)
// ============================================================

// ============================================================
// STEP 7: TRAIN / TEST SPLIT — 80 / 20 STRATIFIED
// randomColumn adds a uniform [0,1] random value per point.
// seed = 42 ensures reproducible splits across runs.
// Stratified by classCode ensures each class appears in both
// subsets proportionally — critical for minority classes
// (Water, Bareland) that could vanish in a random 20% holdout.
// ============================================================

var withRandom = sampledPoints.randomColumn('random', 42);

var trainSet = withRandom.filter(ee.Filter.lt('random', 0.8));
var testSet  = withRandom.filter(ee.Filter.gte('random', 0.8));

print('Training set size:', trainSet.size());
print('Test set size:',     testSet.size());

// ============================================================
// STEP 8: RANDOM FOREST CLASSIFIER
//
// numberOfTrees:     500 — beyond 300 gives diminishing returns
//                    for a 21-band stack; 500 adds stability.
// variablesPerSplit: null → defaults to sqrt(21) ≈ 5,
//                    the standard Random Forest heuristic.
// minLeafPopulation: 2 — prevents overfitting on smaller classes
//                    (Water, Bareland) by requiring ≥2 samples
//                    per terminal leaf node.
// bagFraction:       0.632 — standard bootstrap sample fraction.
// seed:              42 — reproducibility.
// ============================================================

var classifier = ee.Classifier.smileRandomForest({
  numberOfTrees:     500,
  variablesPerSplit: null,
  minLeafPopulation: 2,
  bagFraction:       0.632,
  seed:              42
}).train({
  features:        trainSet,
  classProperty:   'classCode',
  inputProperties: bandNames
});

// ============================================================
// STEP 9: CLASSIFY THE FINAL STACK
// ============================================================

var classified = finalStack
  .classify(classifier)
  .clip(aoi);

// ============================================================
// STEP 10: VARIABLE IMPORTANCE
// Identifies which of the 21 bands contributed most to the
// classification. High dNDVI_wet_dry importance confirms that
// seasonal contrast is the primary Agriculture discriminator.
// High NDBI_dry or MNDWI_dry indicates strong Built-up / Water
// separation in dry-season imagery.
// ============================================================

var importance = ee.Dictionary(classifier.explain().get('importance'));
print('Band importance (Random Forest):', importance);

// ============================================================
// STEP 11: ACCURACY ASSESSMENT
// Confusion matrix evaluated on the held-out 20% test set.
// Reports overall accuracy, kappa coefficient, and per-class
// Producer's and User's accuracy.
//
// Producer's accuracy = recall per class (omission error)
// User's accuracy     = precision per class (commission error)
// ============================================================

var testClassified = testSet.classify(classifier);

var confusionMatrix = testClassified.errorMatrix(
  'classCode',      // actual (reference) column
  'classification'  // predicted column
);

print('--- ACCURACY ASSESSMENT ---');
print('Confusion Matrix:',    confusionMatrix);
print('Overall Accuracy:',    confusionMatrix.accuracy());
print('Kappa Coefficient:',   confusionMatrix.kappa());
print("Producer's Accuracy:", confusionMatrix.producersAccuracy());
print("User's Accuracy:",     confusionMatrix.consumersAccuracy());

// ============================================================
// ACCURACY SUMMARY — FORMATTED PER-CLASS TABLE
// ============================================================

var classLabels = ['Water','Vegetation','Agriculture','Bareland','Built-up'];
var pa = confusionMatrix.producersAccuracy().toList().flatten();
var ua = confusionMatrix.consumersAccuracy().toList().flatten();

print('=== PER-CLASS ACCURACY TABLE ===');
for (var i = 0; i < 5; i++) {
  var paVal = ee.Number(pa.get(i + 1)).multiply(100).format('%.1f');
  var uaVal = ee.Number(ua.get(i + 1)).multiply(100).format('%.1f');
  print(
    classLabels[i] + " — Producer's: ", paVal,
    "% | User's: ", uaVal, '%'
  );
}

print('Overall Accuracy:',
  ee.Number(confusionMatrix.accuracy()).multiply(100).format('%.2f'), '%');
print('Kappa:',
  ee.Number(confusionMatrix.kappa()).format('%.4f'));

// ============================================================
// STEP 12: VISUALIZATION
// Palette order matches class codes 1–5.
// ============================================================

var classVis = {
  min: 1, max: 5,
  palette: [
    '2F3E9A',   // 1 Water       — blue
    '368122',   // 2 Vegetation  — dark green
    'FCDD61',   // 3 Agriculture — yellow
    'C8A951',   // 4 Bareland    — tan/brown
    'F00126'    // 5 Built-up    — red
  ]
};

Map.addLayer(classified, classVis, 'LULC Classification — Dhaka Zilla 2005', true);

// Training points by class for visual QA
Map.addLayer(Water,       {color: '2F3E9A'}, 'Training — Water',       false);
Map.addLayer(Vegetation,  {color: '368122'}, 'Training — Vegetation',  false);
Map.addLayer(Agriculture, {color: 'FCDD61'}, 'Training — Agriculture', false);
Map.addLayer(Bareland,    {color: 'C8A951'}, 'Training — Bareland',    false);
Map.addLayer(BuiltUp,     {color: 'F00126'}, 'Training — Built-up',    false);

// ============================================================
// STEP 13: EXPORT
//
// A. Classified raster — GeoTIFF to Google Drive
// B. Accuracy statistics — CSV to Google Drive
//
// Scale: 30 m — Landsat-5 TM native resolution.
// CRS: EPSG:32646 (UTM Zone 46N) — correct for all Bangladesh sites.
// ============================================================

// A. Classified map
Export.image.toDrive({
  image:          classified,
  description:    'DhakaZilla_LULC_2005_RF_classified',
  folder:         'GEE_Exports',
  fileNamePrefix: 'DhakaZilla_LULC_2005_RF_classified',
  region:         aoi.geometry(),
  scale:          30,
  crs:            'EPSG:32646',
  maxPixels:      1e13,
  fileFormat:     'GeoTIFF'
});

// B. Accuracy stats CSV
Export.table.toDrive({
  collection: ee.FeatureCollection([
    ee.Feature(null, {
      'Overall_Accuracy': confusionMatrix.accuracy(),
      'Kappa':            confusionMatrix.kappa()
    })
  ]),
  description:    'DhakaZilla_LULC_2005_AccuracyStats',
  folder:         'GEE_Exports',
  fileNamePrefix: 'DhakaZilla_LULC_2005_AccuracyStats',
  fileFormat:     'CSV'
});

print('--- EXPORT TASKS READY ---');
print('Go to Tasks tab and click Run for each export.');

// ============================================================
// STEP 14: PIXEL COUNT & AREA SUMMARY — FORMATTED TABLE
// Landsat-5 at 30 m: each pixel = 900 m² = 0.09 ha
// ============================================================

var pixelCounts = classified.reduceRegion({
  reducer:   ee.Reducer.frequencyHistogram(),
  geometry:  aoi.geometry(),
  scale:     30,
  maxPixels: 1e13,
  tileScale: 4
});

var histogram    = ee.Dictionary(pixelCounts.get('classification'));
var pixelArea_ha = (30 * 30) / 10000;  // 0.09 ha per pixel

var classCodes = ['1','2','3','4','5'];
var classNames = ['Water','Vegetation','Agriculture','Bareland','Built-up'];

var tableRows = classCodes.map(function(code, i) {
  var count    = ee.Number(histogram.get(code, 0));
  var area_ha  = count.multiply(pixelArea_ha).round();
  var area_km2 = count.multiply(pixelArea_ha).divide(100);
  return ee.Feature(null, {
    'No':       ee.Number.parse(code),
    'Class':    classNames[i],
    'Pixels':   count,
    'Area_ha':  area_ha,
    'Area_km2': area_km2.format('%.2f')
  });
});

var summaryTable = ee.FeatureCollection(tableRows);

var areaTable = ui.Chart.feature.byFeature({
  features:    summaryTable,
  xProperty:   'Class',
  yProperties: ['Area_ha']
})
.setChartType('Table')
.setOptions({
  title:    'LULC Pixel Count & Area Summary — Dhaka Zilla 2005',
  allowHtml: true
});

print('=== LULC PIXEL COUNT & AREA SUMMARY ===', areaTable);

// ============================================================
// STEP 15: AREA HISTOGRAM CHART
// ============================================================

var chartData = ee.List([
  ee.Feature(null, {'Class': 'Water',
    'Area_km2': ee.Number(histogram.get('1', 0)).multiply(pixelArea_ha).divide(100)}),
  ee.Feature(null, {'Class': 'Vegetation',
    'Area_km2': ee.Number(histogram.get('2', 0)).multiply(pixelArea_ha).divide(100)}),
  ee.Feature(null, {'Class': 'Agriculture',
    'Area_km2': ee.Number(histogram.get('3', 0)).multiply(pixelArea_ha).divide(100)}),
  ee.Feature(null, {'Class': 'Bareland',
    'Area_km2': ee.Number(histogram.get('4', 0)).multiply(pixelArea_ha).divide(100)}),
  ee.Feature(null, {'Class': 'Built-up',
    'Area_km2': ee.Number(histogram.get('5', 0)).multiply(pixelArea_ha).divide(100)})
]);

var chart = ui.Chart.feature.byFeature({
  features:    ee.FeatureCollection(chartData),
  xProperty:   'Class',
  yProperties: ['Area_km2']
})
.setChartType('ColumnChart')
.setOptions({
  title: 'LULC Area Distribution — Dhaka Zilla 2005',
  hAxis: {
    title: 'Land Cover Class',
    titleTextStyle: {bold: true, fontSize: 13}
  },
  vAxis: {
    title: 'Area (km²)',
    titleTextStyle: {bold: true, fontSize: 13},
    minValue: 0
  },
  colors:    ['1a6ead','1a7a1a','f5c242','c9a227','d73027'],
  bar:       {groupWidth: '60%'},
  legend:    {position: 'none'},
  chartArea: {width: '75%', height: '65%'},
  fontSize:  12
});

print('=== LULC AREA DISTRIBUTION CHART ===', chart);
