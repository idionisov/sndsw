import ROOT
import numpy as np
import scipy.ndimage
from array import array
import xml.etree.ElementTree as ET
import matplotlib.pyplot as plt
import shipunit as unit

def hit_finder(slope, intercept, box_centers, box_ds, tol = 0.) :
    """ Finds hits intersected by Hough line """

    # First check if track at center of box is within box limits
    d = np.abs(box_centers[0,:,1] - (box_centers[0,:,0]*slope + intercept))
    center_in_box = d < (box_ds[0,:,1]+tol)/2.

    # Now check if, assuming line is not in box at box center, the slope is large enough for line to clip the box at corner
    clips_corner = np.abs(slope) > np.abs((d - (box_ds[0,:,1]+tol)/2.)/(box_ds[0,:,0]+tol)/2.)

    # If either of these is true, line goes through hit:
    hit_mask = np.logical_or(center_in_box, clips_corner)

    # Return indices
    return np.where(hit_mask)[0]

class hough() :
    """ Hough transform implementation """

    def __init__(self, n_yH, yH_range, n_xH, xH_range, z_offset, Hformat, space_scale, det_Zlen, squaretheta = False, smooth = True) :

        self.n_yH = n_yH
        self.n_xH = n_xH

        self.yH_range = yH_range
        self.xH_range = xH_range

        self.z_offset = z_offset
        self.HoughSpace_format = Hformat
        self.space_scale = space_scale

        self.det_Zlen = det_Zlen

        self.smooth = smooth

        self.yH_bins = np.linspace(self.yH_range[0], self.yH_range[1], n_yH)
        if not squaretheta :
            self.xH_bins = np.linspace(self.xH_range[0], self.xH_range[1], n_xH)
        else :
            self.xH_bins = np.linspace(np.sign(self.xH_range[0])*(self.xH_range[0]**0.5), np.sign(self.xH_range[1])*(self.xH_range[1]**0.5), n_xH)
            self.xH_bins = np.sign(self.xH_bins)*np.square(self.xH_bins)

        self.cos_thetas = np.cos(self.xH_bins)
        self.sin_thetas = np.sin(self.xH_bins)

        self.xH_i = np.array(list(range(n_xH)))

        # A back-up Hough space designed to have more/less bins wrt the default one above.
        # It is useful when fitting some low-E muon tracks, which are curved due to mult. scattering.
        self.n_yH_scaled = int(n_yH*space_scale)
        self.n_xH_scaled = int(n_xH*space_scale)
        self.yH_bins_scaled = np.linspace(self.yH_range[0], self.yH_range[1], self.n_yH_scaled)
        if not squaretheta :
            self.xH_bins_scaled= np.linspace(self.xH_range[0], self.xH_range[1], self.n_xH_scaled)
        else :
            self.xH_bins_scaled = np.linspace(np.sign(self.xH_range[0])*(self.xH_range[0]**0.5), np.sign(self.xH_range[1])*(self.xH_range[1]**0.5), self.n_xH_scaled)
            self.xH_bins_scaled = np.sign(self.xH_bins_scaled)*np.square(self.xH_bins_scaled)

        self.cos_thetas_scaled = np.cos(self.xH_bins_scaled)
        self.sin_thetas_scaled = np.sin(self.xH_bins_scaled)

        self.xH_i_scaled = np.array(list(range(self.n_xH_scaled)))

    def fit(self, hit_collection, is_scaled, draw, weights = None) :

        if not is_scaled:
           n_xH = self.n_xH
           n_yH = self.n_yH
           cos_thetas = self.cos_thetas
           sin_thetas = self.sin_thetas
           xH_bins = self.xH_bins
           yH_bins = self.yH_bins
           xH_i = self.xH_i
           res = self.res
        else:
           n_xH = self.n_xH_scaled
           n_yH = self.n_yH_scaled
           cos_thetas = self.cos_thetas_scaled
           sin_thetas = self.sin_thetas_scaled
           xH_bins = self.xH_bins_scaled
           yH_bins = self.yH_bins_scaled
           xH_i = self.xH_i_scaled
           res = self.res*self.space_scale

        self.accumulator = np.zeros((n_yH, n_xH))
        for i_hit, hit in enumerate(hit_collection) :
            shifted_hitZ = hit[0] - self.z_offset
            if self.HoughSpace_format == 'normal':
                 hit_yH = shifted_hitZ*cos_thetas + hit[1]*sin_thetas
            elif self.HoughSpace_format == 'linearSlopeIntercept':
                 hit_yH = hit[1] - shifted_hitZ*xH_bins
            elif self.HoughSpace_format== 'linearIntercepts':
                 hit_yH = (self.det_Zlen*hit[1] - shifted_hitZ*xH_bins)/(self.det_Zlen - shifted_hitZ)
            out_of_range = np.logical_and(hit_yH > self.yH_range[0], hit_yH < self.yH_range[1])
            hit_yH_i = np.floor((hit_yH[out_of_range] - self.yH_range[0])/(self.yH_range[1] - self.yH_range[0])*n_yH).astype(np.int_)

            if weights is not None :
                self.accumulator[hit_yH_i, xH_i[out_of_range]] += weights[i_hit]
            else :
                self.accumulator[hit_yH_i, xH_i[out_of_range]] += 1

        # Smooth accumulator
        if self.smooth_full :
            self.accumulator = scipy.ndimage.gaussian_filter(self.accumulator, self.sigma, truncate=self.truncate)

        # This might be useful for debugging, but leave out for now.
        if draw :
            plt.figure()
            plt.imshow(self.accumulator, origin = "lower", extent = [self.xH_range[0], self.xH_range[-1], self.yH_range[0], self.yH_range[-1]], aspect = "auto")
            if self.HoughSpace_format == 'normal':
               plt.xlabel(r"$\theta$ [rad]")
               plt.ylabel("r [cm]")
            elif self.HoughSpace_format == 'linearSlopeIntercept':
               plt.xlabel("slope")
               plt.ylabel("intercept @ 1st plane [cm]")
            elif self.HoughSpace_format == 'linearIntercepts':
               plt.xlabel("intercept @ last plane [cm]")
               plt.ylabel("intercept @ 1st plane [cm]")
            plt.tight_layout()
            plt.show()

        if self.smooth_full:
          # In case of multiple occurrences of the maximum values, argmax returns
          # the indices corresponding to the first occurrence(along 1st axis).
          i_max = np.unravel_index(self.accumulator.argmax(), self.accumulator.shape)
        else:
          # In case there are more than 1 bins with the maximal Nentries, check if the n-th quantile of
          # found peaks along 'slope' axis(yH axis) enloses <n-th quantile> portion of all maxima 'slope' bins
          # within a specified range. It is advisable that that range is consistent with
          # the detector angular resolution.
          maxima = np.argwhere(self.accumulator == np.amax(self.accumulator))
          if len(maxima) == 1:
            i_max = maxima[0]
          elif len(maxima)==0 or (len(maxima) > 1 and self.HoughSpace_format == 'linearIntercepts'):
               # if no reasonable way to select btw maxima, force track-build failure
               # to be decided what to do in 'linearIntercepts' case and multiple maxima
               return(-999, -999)
          elif len(maxima) > 1 and abs(min([x[1] for x in maxima]) - max([x[1] for x in maxima])) < res:
               i_max = maxima[0]
          else:
            # FIXME: the next two lines can be a single line command for sure
            maxima_slopesAxis_list = list([x[1] for x in maxima])
            maxima_slopesAxis_list = np.asarray(maxima_slopesAxis_list)
            quantile = np.quantile(maxima_slopesAxis_list, self.n_quantile)
            Nwithin = 0
            # FIXME: a more elegant 'hidden' loop is maybe possible here too
            for item in maxima:
               if abs(item[1]-quantile)< res:
                 Nwithin += 1
            if Nwithin/len(maxima) > self.n_quantile:
               i_x = min([x[1] for x in maxima], key=lambda b: abs(b-quantile))
               for im in maxima:
                 if im[1] == i_x : i_max = im
            else:
                 # if no reasonable way to select btw maxima, force track-build failure
                 return(-999, -999)

        found_yH = yH_bins[int(i_max[0])]
        found_xH = xH_bins[int(i_max[1])]

        if self.HoughSpace_format == 'normal':
           slope = -1./np.tan(found_xH)
           interceptShift = found_yH/np.sin(found_xH)
           intercept = (np.tan(found_xH)*interceptShift + self.z_offset)/np.tan(found_xH)
        elif self.HoughSpace_format == 'linearSlopeIntercept':
           slope = found_xH
           intercept = found_yH - slope*self.z_offset
        elif self.HoughSpace_format == 'linearIntercepts':
           slope = (found_xH - found_yH)/self.det_Zlen
           intercept = found_yH - slope*self.z_offset

        return (slope, intercept)

    def fit_randomize(self, hit_collection, hit_d, n_random, is_scaled, draw, weights = None) :
        success = True
        if not len(hit_collection) :
            return (-1, -1, [[],[]], [], False)

        # Randomize hits
        if (n_random > 0) :
            random_hit_collection = []
            for i_random in range(n_random) :
                random_hits = np.random.uniform(size = hit_collection.shape) - 0.5
                random_hits *= hit_d
                random_hits += hit_collection
                random_hit_collection.append(random_hits)

            random_hit_collection = np.concatenate(random_hit_collection)
            if weights is not None :
                weights = np.tile(weights, n_random)

            fit = self.fit(random_hit_collection, is_scaled, draw, weights)
        else :
            fit = self.fit(hit_collection, is_scaled, draw, weights)

        return fit

    def find_peaks(self, footprint_size=5, min_votes=0.5, max_peaks=15, max_angle=None, target_window=None, z_target=None):
        if not hasattr(self, 'accumulator') or np.amax(self.accumulator) < min_votes:
            return []

        acc = np.copy(self.accumulator)

        if max_angle is not None or (target_window is not None and z_target is not None):
            tw_tuple = tuple(target_window) if target_window is not None else None
            mask_key = (max_angle, tw_tuple, z_target, self.accumulator.shape, self.HoughSpace_format)
            if not hasattr(self, '_cached_fiducial_mask') or getattr(self, '_cached_fiducial_mask_key', None) != mask_key:
                y_grid, x_grid = np.meshgrid(self.yH_bins, self.xH_bins, indexing='ij')
                if self.HoughSpace_format == 'linearSlopeIntercept':
                    slopes = x_grid
                    intercepts = y_grid - slopes * self.z_offset
                elif self.HoughSpace_format == 'normal':
                    tan_x = np.tan(x_grid)
                    valid_sin = (np.abs(np.sin(x_grid)) > 1e-5) & (np.abs(tan_x) > 1e-5)
                    slopes = np.zeros_like(x_grid)
                    intercepts = np.zeros_like(x_grid)
                    slopes[valid_sin] = -1.0 / tan_x[valid_sin]
                    intercept_shift = y_grid[valid_sin] / np.sin(x_grid[valid_sin])
                    intercepts[valid_sin] = (tan_x[valid_sin] * intercept_shift + self.z_offset) / tan_x[valid_sin]
                elif self.HoughSpace_format == 'linearIntercepts':
                    slopes = (x_grid - y_grid) / self.det_Zlen
                    intercepts = y_grid - slopes * self.z_offset
                else:
                    slopes = x_grid
                    intercepts = y_grid

                mask = np.ones_like(acc, dtype=bool)
                if max_angle is not None:
                    mask &= (np.abs(slopes) <= max_angle)
                if target_window is not None and z_target is not None:
                    pos_tgt = slopes * z_target + intercepts
                    mask &= (pos_tgt >= target_window[0]) & (pos_tgt <= target_window[1])
                self._cached_fiducial_mask = mask
                self._cached_fiducial_mask_key = mask_key

            acc[~self._cached_fiducial_mask] = 0.0

        if np.amax(acc) < min_votes:
            return []

        footprint = np.ones((footprint_size, footprint_size), dtype=bool)
        local_max = (acc == scipy.ndimage.maximum_filter(acc, footprint=footprint)) & (acc >= min_votes)
        peak_coords = np.argwhere(local_max)

        peaks = []
        for r, c in peak_coords:
            votes = float(acc[r, c])
            found_yH = self.yH_bins[r]
            found_xH = self.xH_bins[c]
            if self.HoughSpace_format == 'linearSlopeIntercept':
                slope = found_xH
                intercept = found_yH - slope * self.z_offset
            elif self.HoughSpace_format == 'normal':
                tan_x = np.tan(found_xH)
                if abs(tan_x) < 1e-5:
                    continue
                slope = -1.0 / tan_x
                intercept_shift = found_yH / np.sin(found_xH)
                intercept = (tan_x * intercept_shift + self.z_offset) / tan_x
            elif self.HoughSpace_format == 'linearIntercepts':
                slope = (found_xH - found_yH) / self.det_Zlen
                intercept = found_yH - slope * self.z_offset
            else:
                slope = found_xH
                intercept = found_yH

            peaks.append({
                "slope": float(slope),
                "intercept": float(intercept),
                "votes": votes,
                "bin": (r, c),
            })

        peaks.sort(key=lambda p: -p["votes"])
        return peaks[:max_peaks]

def numPlanesHit(systems, detector_ids) :
    scifi_stations = []
    mufi_ds_planes = []
    mufi_us_planes = []

    scifi_stations.append( detector_ids[systems == 0]//1000000 )
    mufi_ds_planes.append( (detector_ids[systems == 3]%10000)//1000 )
    mufi_us_planes.append( (detector_ids[systems == 2]%10000)//1000 )

    return len(np.unique(scifi_stations)) + len(np.unique(mufi_ds_planes)) + len(np.unique(mufi_us_planes))

class MuonReco(ROOT.FairTask) :
    " Muon reconstruction "

    def Init(self) :

        self.logger = ROOT.FairLogger.GetLogger()
        if self.logger.IsLogNeeded(ROOT.fair.Severity.info):
           print("Initializing muon reconstruction task!")

        self.lsOfGlobals  = ROOT.gROOT.GetListOfGlobals()
        self.scifiDet = self.lsOfGlobals.FindObject('Scifi')
        self.mufiDet = self.lsOfGlobals.FindObject('MuFilter')
        self.ioman = ROOT.FairRootManager.Instance()

        # Pass input data through to output.
        # self.Passthrough()

        # MC or data - needed for hit timing unit
        if self.ioman.GetInTree().GetName() == 'rawConv': self.isMC = False
        else: self.isMC = True

        # Fetch digi hit collections from online if exist
        sink = self.ioman.GetSink()
        eventTree = None
        if sink:   eventTree = sink.GetOutTree()
        if eventTree:
            self.MuFilterHits = eventTree.Digi_MuFilterHits
            self.ScifiHits       = eventTree.Digi_ScifiHits
            self.EventHeader        = eventTree.EventHeader
        else:
            # Use standard ROOT to access branches and not the FairRoot way
            # of getting objects from the i/o manager. The latter was initially
            # broken in v19 and fixed in a patch release.
            self.MuFilterHits = self.ioman.GetInTree().Digi_MuFilterHits
            self.ScifiHits = self.ioman.GetInTree().Digi_ScifiHits
            self.EventHeader = self.ioman.GetInTree().EventHeader

        if self.MuFilterHits == None :
            raise RuntimeError("Digi_MuFilterHits not found in input file.")
        if self.ScifiHits == None :
            raise RuntimeError("Digi_ScifiHits not found in input file.")
        if self.EventHeader == None :
            raise RuntimeError("EventHeader not found in input file.")

        # Initialize event counters in case scaling of events is required
        self.scale = 1
        self.events_run = 0

        # Initialize hough transform - reading parameter xml file
        tree = ET.parse(self.par_file)
        root = tree.getroot()

        # Output track in genfit::Track or sndRecoTrack format
        # Check if genfit::Track format is already forced
        if hasattr(self, "genfitTrack"): pass
        else: self.genfitTrack = int(root[0].text)

        self.draw = int(root[1].text)

        track_case_exists = False
        for case in root.findall('tracking_case'):
            if case.get('name') == self.tracking_case:
               track_case_exists = True
               # Use SciFi hits or clusters
               self.Scifi_meas = int(case.find('use_Scifi_clust').text)
               # Maximum absolute value of reconstructed angle (+/- 1 rad is the maximum angle to form a triplet in the SciFi)
               max_angle = float(case.find('max_angle').text) if case.find('max_angle') is not None else 1.0
               self.max_angle = max_angle
               self.max_opening_angle = float(case.find('max_opening_angle').text) if case.find('max_opening_angle') is not None else 999.0
               self.min_opening_angle = float(case.find('min_opening_angle').text) if case.find('min_opening_angle') is not None else 0.002
               self.delta_zCross_max = float(case.find('delta_zCross_max').text) if case.find('delta_zCross_max') is not None else 100.0
               self.zCross_min = float(case.find('zCross_min').text) if case.find('zCross_min') is not None else 200.0
               self.zCross_max = float(case.find('zCross_max').text) if case.find('zCross_max') is not None else 490.0
               self.delta_zDS3_max = float(case.find('delta_zDS3_max').text) if case.find('delta_zDS3_max') is not None else 30.0
               self.z_ds3 = float(case.find('z_ds3').text) if case.find('z_ds3') is not None else 543.0
               self.min_unique_planes = int(case.find('min_unique_planes').text) if case.find('min_unique_planes') is not None else 1
               self.z_plane = float(case.find('z_plane').text) if case.find('z_plane') is not None else 352.0
               self.x_area = (float(case.find('x_area_min').text), float(case.find('x_area_max').text)) if case.find('x_area_min') is not None else None
               self.y_area = (float(case.find('y_area_min').text), float(case.find('y_area_max').text)) if case.find('y_area_min') is not None else None
               # DS hit time window [ns]: drop DS hits later than t_ref + ds_time_window, where t_ref is the
               # ds_time_ref_rank-th earliest DS hit time of the event. 0 (default) = off.
               self.ds_time_window = float(case.find('ds_time_window').text) if case.find('ds_time_window') is not None else 0.0
               self.ds_time_ref_rank = int(case.find('ds_time_ref_rank').text) if case.find('ds_time_ref_rank') is not None else 1

               # Hough space representation
               Hspace_format_exists = False
               for rep in case.findall('Hough_space_format'):
                   if rep.get('name') == self.Hough_space_format:
                      Hspace_format_exists = True
                      # Number of bins per Hough accumulator axes and range
                      ''' xH and yH are the abscissa and ordinate of the Hough parameter space
                          xz and yz represent horizontal and vertical projections
                          in the SNDLHC physics coord. system '''
                      n_accumulator_yH = int(rep.find('N_yH_bins').text)
                      yH_min_xz = float(rep.find('yH_min_xz').text)
                      yH_max_xz = float(rep.find('yH_max_xz').text)
                      yH_min_yz = float(rep.find('yH_min_yz').text)
                      yH_max_yz = float(rep.find('yH_max_yz').text)
                      n_accumulator_xH = int(rep.find('N_xH_bins').text)
                      xH_min_xz = float(rep.find('xH_min_xz').text)
                      xH_max_xz = float(rep.find('xH_max_xz').text)
                      xH_min_yz = float(rep.find('xH_min_yz').text)
                      xH_max_yz = float(rep.find('xH_max_yz').text)

                   else: continue
               if not Hspace_format_exists:
                  raise RuntimeError("Unknown Hough space format, check naming in parameter xml file.")

               # A scale factor for a back-up Hough space having more/less bins than the default one
               # It is useful when fitting some low-E muon tracks, which are curved due to mult. scattering.
               self.HT_space_scale = 1 if case.find('HT_space_scale')==None else float(case.find('HT_space_scale').text)

               # Number of random throws per hit
               self.n_random = int(case.find('n_random').text)
               # MuFilter weight. Muon filter hits are thrown more times than scifi
               self.muon_weight = int(case.find('mufi_weight').text)
               # Minimum number of planes hit in each of the downstream muon filter (if muon filter hits used) or scifi (if muon filter hits not used) views to try to reconstruct a muon
               self.min_planes_hit = int(case.find('min_planes_hit').text)

               # Maximum number of muons to find. To avoid spending too much time on events with lots of downstream activity.
               self.max_reco_muons = int(case.find('max_reco_muons').text)

               # How far away from Hough line hits will be assigned to the muon, for Kalman tracking
               self.tolerance = float(case.find('tolerance').text)

               # Which hits to use for track fitting.
               self.hits_to_fit = case.find('hits_to_fit').text.strip()
               # Which hits to use for triplet condition.
               self.hits_for_triplet = case.find('hits_for_hough').text.strip() if case.find('hits_to_validate')==None else case.find('hits_to_validate').text.strip()

               # Detector plane masking. If flag is active, a plane will be masked if its N_hits > Nhits_per_plane.
               # In any case, plane masking will only be applied if solely Scifi hits are used in HT as it is
               # a measure against having many maxima in HT space.
               self.mask_plane = int(case.find('mask_plane').text)
               self.Nhits_per_plane = int(case.find('Nhits_per_plane').text)

               # Enable Gaussian smoothing over the full accumulator space.
               self.smooth_full  = int(case.find('smooth_full').text)
               # Gaussian smoothing parameters. The kernel size is determined as 2*int(truncate*sigma+0.5)+1
               self.sigma = float(case.find('sigma').text)
               self.truncate = float(case.find('truncate').text)
               # Helpers to pick up one of many HT space maxima
               self.n_quantile = float(case.find('n_quantile').text)
               self.res = int(case.find('res').text)

            else: continue
        if not track_case_exists:
           raise RuntimeError("Unknown tracking case, check naming in parameter xml file.")

        # Get sensor dimensions from geometry
        self.MuFilter_ds_dx = self.mufiDet.GetConfParF("MuFilter/DownstreamBarY") # Assume y dimensions in vertical bars are the same as x dimensions in horizontal bars.
        self.MuFilter_ds_dy = self.mufiDet.GetConfParF("MuFilter/DownstreamBarY") # Assume y dimensions in vertical bars are the same as x dimensions in horizontal bars.
        self.MuFilter_ds_dz = self.mufiDet.GetConfParF("MuFilter/DownstreamBarZ")

        self.MuFilter_us_dx = self.mufiDet.GetConfParF("MuFilter/UpstreamBarX")
        self.MuFilter_us_dy = self.mufiDet.GetConfParF("MuFilter/UpstreamBarY")
        self.MuFilter_us_dz = self.mufiDet.GetConfParF("MuFilter/UpstreamBarZ")

        self.Scifi_dx = self.scifiDet.GetConfParF("Scifi/channel_width")
        self.Scifi_dy = self.scifiDet.GetConfParF("Scifi/channel_width")
        self.Scifi_dz = self.scifiDet.GetConfParF("Scifi/epoxymat_z") # From Scifi.cxx This is the variable used to define the z dimension of SiPM channels, so seems like the right dimension to use.

        # Get number of readout channels
        self.MuFilter_us_nSiPMs = self.mufiDet.GetConfParI("MuFilter/UpstreamnSiPMs")*self.mufiDet.GetConfParI("MuFilter/UpstreamnSides")
        self.MuFilter_ds_nSiPMs_hor = self.mufiDet.GetConfParI("MuFilter/DownstreamnSiPMs")*self.mufiDet.GetConfParI("MuFilter/DownstreamnSides")
        self.MuFilter_ds_nSiPMs_vert = self.mufiDet.GetConfParI("MuFilter/DownstreamnSiPMs")

        self.Scifi_nPlanes    = self.scifiDet.GetConfParI("Scifi/nscifi")
        self.DS_nPlanes       = self.mufiDet.GetConfParI("MuFilter/NDownstreamPlanes")
        self.max_n_hits_plane = 3
        self.max_n_Scifi_hits = self.max_n_hits_plane*2*self.Scifi_nPlanes
        self.max_n_DS_hits    = self.max_n_hits_plane*(2*self.DS_nPlanes-1)

        # get the distance between 1st and last detector planes to be used in the track fit.
        # a z_offset is used to shift detector hits so to have smaller Hough parameter space
        # Using geometers measurements! For safety, add a 5-cm-buffer in detector lengths and a 2.5-cm one to z_offset.
        # This is done to account for possible det. position shifts/mismatches going from geom. measurements and sndsw physics CS.
        if self.hits_for_triplet.find('sf') >= 0 and self.hits_for_triplet.find('ds') >= 0:
           det_Zlen = (self.mufiDet.GetConfParF("MuFilter/Muon9Dy") - self.scifiDet.GetConfParF("Scifi/Ypos0"))*unit.cm + 5.0*unit.cm
           z_offset = self.scifiDet.GetConfParF("Scifi/Ypos0")*unit.cm - 2.5*unit.cm
        elif self.hits_for_triplet == 'sf':
           det_Zlen = (self.scifiDet.GetConfParF("Scifi/Ypos4") - self.scifiDet.GetConfParF("Scifi/Ypos0"))*unit.cm + 5.0*unit.cm
           z_offset = self.scifiDet.GetConfParF("Scifi/Ypos0")*unit.cm - 2.5*unit.cm
        elif self.hits_for_triplet == 'ds':
           det_Zlen = (self.mufiDet.GetConfParF("MuFilter/Muon9Dy") - self.mufiDet.GetConfParF("MuFilter/Muon6Dy"))*unit.cm + 5.0*unit.cm
           z_offset = self.mufiDet.GetConfParF("MuFilter/Muon6Dy")*unit.cm - 2.5*unit.cm
        # this use case is not tested with an z offset yet
        if self.tracking_case.find('nu_') >= 0: z_offset = 0*unit.cm
        #other use cases come here if ever added

        # Initialize Hough transforms for both views:
        if self.Hough_space_format == 'normal':
            # rho-theta representation - must exclude theta range for tracks passing < 3 det. planes
            self.h_ZX = hough(n_accumulator_yH, [yH_min_xz, yH_max_xz], n_accumulator_xH, [-max_angle+np.pi/2., max_angle+np.pi/2.], z_offset, self.Hough_space_format, self.HT_space_scale, det_Zlen)
            self.h_ZY = hough(n_accumulator_yH, [yH_min_yz, yH_max_yz], n_accumulator_xH, [-max_angle+np.pi/2., max_angle+np.pi/2.], z_offset, self.Hough_space_format, self.HT_space_scale, det_Zlen)
        else:
            self.h_ZX = hough(n_accumulator_yH, [yH_min_xz, yH_max_xz], n_accumulator_xH, [xH_min_xz, xH_max_xz], z_offset, self.Hough_space_format, self.HT_space_scale, det_Zlen)
            self.h_ZY = hough(n_accumulator_yH, [yH_min_yz, yH_max_yz], n_accumulator_xH, [xH_min_yz, xH_max_yz], z_offset, self.Hough_space_format, self.HT_space_scale, det_Zlen)

        self.h_ZX.smooth_full = self.smooth_full
        self.h_ZY.smooth_full = self.smooth_full
        self.h_ZX.sigma = self.sigma
        self.h_ZX.truncate = self.truncate
        self.h_ZY.sigma = self.sigma
        self.h_ZY.truncate = self.truncate

        self.h_ZX.n_quantile = self.n_quantile
        self.h_ZX.res = self.res
        self.h_ZY.n_quantile = self.n_quantile
        self.h_ZY.res = self.res

        if self.hits_to_fit == "sf" : self.track_type = 11
        elif self.hits_to_fit == "ds": self.track_type = 13
        else : self.track_type = 15

        # To keep temporary detector information
        self.a = ROOT.TVector3()
        self.b = ROOT.TVector3()

        # check if track container exists
        if self.ioman.GetObject('Reco_MuonTracks') != None:
             self.kalman_tracks = self.ioman.GetObject('Reco_MuonTracks')
             if self.logger.IsLogNeeded(ROOT.fair.Severity.info):
                print('Branch activated by another task!')
        else:
        # Now initialize output in genfit::track or sndRecoTrack format
           if self.genfitTrack:
              self.kalman_tracks = ROOT.TObjArray(10)
              if hasattr(self, "standalone") and self.standalone:
                 self.ioman.Register("Reco_MuonTracks", self.ioman.GetFolderName(), self.kalman_tracks, ROOT.kTRUE)
           else:
              self.kalman_tracks = ROOT.TClonesArray("sndRecoTrack", 10)
              if hasattr(self, "standalone") and self.standalone:
                 self.ioman.Register("Reco_MuonTracks", "", self.kalman_tracks, ROOT.kTRUE)

        # initialize detector class with EventHeader(runN), if SNDLHCEventHeader detected
        # only needed if using HT tracking manager, i.e. standalone
        if self.EventHeader.IsA().GetName()=='SNDLHCEventHeader' and hasattr(self, "standalone") and self.standalone and not self.isMC :
           self.scifiDet.InitEvent(self.EventHeader)
           self.mufiDet.InitEvent(self.EventHeader)

        # internal storage of clusters
        if self.Scifi_meas: self.clusScifi = ROOT.TObjArray(100)

        # Kalman filter stuff

        geoMat = ROOT.genfit.TGeoMaterialInterface()
        bfield = ROOT.genfit.ConstField(0, 0, 0)
        fM = ROOT.genfit.FieldManager.getInstance()
        fM.init(bfield)
        ROOT.genfit.MaterialEffects.getInstance().init(geoMat)
        ROOT.genfit.MaterialEffects.getInstance().setNoEffects()

        self.kalman_fitter = ROOT.genfit.KalmanFitter()
        self.kalman_fitter.setMaxIterations(50)
        self.kalman_sigmaScifi_spatial = self.Scifi_dx / 12**0.5
        self.kalman_sigmaMufiUS_spatial = self.MuFilter_us_dy / 12**0.5
        self.kalman_sigmaMufiDS_spatial = self.MuFilter_ds_dy/ 12**0.5

        # Init() MUST return int
        return 0

    def SetScaleFactor(self, scale):
        self.scale = scale

    def SetParFile(self, file_name):
        self.par_file = file_name

    def SetDeltaZCrossMax(self, delta_zCross_max):
        self.delta_zCross_max = delta_zCross_max

    def SetZCrossMin(self, zCross_min):
        self.zCross_min = zCross_min

    def SetZCrossMax(self, zCross_max):
        self.zCross_max = zCross_max

    def SetDeltaZDS3Max(self, delta_zDS3_max):
        self.delta_zDS3_max = delta_zDS3_max

    def SetZDS3(self, z_ds3):
        self.z_ds3 = z_ds3

    def SetTrackingCase(self, case):
        self.tracking_case = case

    def SetHoughSpaceFormat(self, Hspace_format):
        self.Hough_space_format = Hspace_format

    def ForceGenfitTrackFormat(self):
        self.genfitTrack = 1

    # flag showing the task is run seperately from other tracking tasks
    def SetStandalone(self):
        self.standalone = 1

    def Passthrough(self) :
        T = self.ioman.GetInTree()

        for x in T.GetListOfBranches():
             obj_name = x.GetName()
             if self.ioman.GetObject(obj_name) == None :
                 continue
             self.ioman.Register(obj_name, self.ioman.GetFolderName(), self.ioman.GetObject(obj_name), ROOT.kTRUE)

    def build_and_fit_kalman_track(self, track_hits_ZX, track_hits_ZY, hit_collection):
        """Builds a GenFit Track from ZX and ZY associated hits, runs KalmanFitter, and saves track if converged."""
        if len(track_hits_ZX) == 0 and len(track_hits_ZY) == 0:
            return False

        posM = ROOT.TVector3(0, 0, 0.)
        momM = ROOT.TVector3(0, 0, 100.)  # default track with high momentum

        # approximate covariance
        covM = ROOT.TMatrixDSym(6)
        if self.hits_to_fit.find('sf') >= 0:
            res = self.kalman_sigmaScifi_spatial
        if self.hits_to_fit == 'ds':
            res = self.kalman_sigmaMufiDS_spatial
        for i in range(3):   covM[i][i] = res * res
        for i in range(3, 6): covM[i][i] = ROOT.TMath.Power(res / (4. * 2.) / ROOT.TMath.Sqrt(3), 2)
        rep = ROOT.genfit.RKTrackRep(13)

        # start state
        state = ROOT.genfit.MeasuredStateOnPlane(rep)
        rep.setPosMomCov(state, posM, momM, covM)

        # create track
        seedState = ROOT.TVectorD(6)
        seedCov   = ROOT.TMatrixDSym(6)
        rep.get6DStateCov(state, seedState, seedCov)

        theTrack = ROOT.genfit.Track(rep, seedState, seedCov)

        # Sort measurements in Z
        hit_z = np.concatenate([hit_collection["pos"][2][hit_collection["vert"]][track_hits_ZX],
                                hit_collection["pos"][2][~hit_collection["vert"]][track_hits_ZY]])

        hit_A0 = np.concatenate([hit_collection["pos"][0][hit_collection["vert"]][track_hits_ZX],
                                 hit_collection["pos"][0][~hit_collection["vert"]][track_hits_ZY]])

        hit_A1 = np.concatenate([hit_collection["pos"][1][hit_collection["vert"]][track_hits_ZX],
                                 hit_collection["pos"][1][~hit_collection["vert"]][track_hits_ZY]])

        hit_B0 = np.concatenate([hit_collection["B"][0][hit_collection["vert"]][track_hits_ZX],
                                 hit_collection["B"][0][~hit_collection["vert"]][track_hits_ZY]])

        hit_B1 = np.concatenate([hit_collection["B"][1][hit_collection["vert"]][track_hits_ZX],
                                 hit_collection["B"][1][~hit_collection["vert"]][track_hits_ZY]])

        hit_B2 = np.concatenate([hit_collection["B"][2][hit_collection["vert"]][track_hits_ZX],
                                 hit_collection["B"][2][~hit_collection["vert"]][track_hits_ZY]])

        hit_detid = np.concatenate([hit_collection["detectorID"][hit_collection["vert"]][track_hits_ZX],
                                    hit_collection["detectorID"][~hit_collection["vert"]][track_hits_ZY]])

        kalman_spatial_sigma = np.concatenate([hit_collection["d"][0][hit_collection["vert"]][track_hits_ZX] / 12**0.5,
                                               hit_collection["d"][1][~hit_collection["vert"]][track_hits_ZY] / 12**0.5])

        # Maximum distance. Use (d_xy/2**2 + d_z/2**2)**0.5
        kalman_max_dis = np.concatenate([((hit_collection["d"][0][hit_collection["vert"]][track_hits_ZX]/2.)**2 +
                                          (hit_collection["d"][2][hit_collection["vert"]][track_hits_ZX]/2.)**2)**0.5,
                                         ((hit_collection["d"][1][~hit_collection["vert"]][track_hits_ZY]/2.)**2 +
                                          (hit_collection["d"][2][~hit_collection["vert"]][track_hits_ZY]/2.)**2)**0.5])

        hitID = 0
        hit_time = {}
        for ch in range(hit_collection["time"].shape[0]):
            hit_time[ch] = np.concatenate([hit_collection["time"][ch][hit_collection["vert"]][track_hits_ZX],
                                           hit_collection["time"][ch][~hit_collection["vert"]][track_hits_ZY]])

        for i_z_sorted in hit_z.argsort():
            tp = ROOT.genfit.TrackPoint()
            hitCov = ROOT.TMatrixDSym(7)
            hitCov[6][6] = kalman_spatial_sigma[i_z_sorted]**2

            measurement = ROOT.genfit.WireMeasurement(
                ROOT.TVectorD(
                    7, array('d', [
                        hit_A0[i_z_sorted],
                        hit_A1[i_z_sorted],
                        hit_z[i_z_sorted],
                        hit_B0[i_z_sorted],
                        hit_B1[i_z_sorted],
                        hit_B2[i_z_sorted],
                        0.
                    ])
                ),
                hitCov,
                1,
                6,
                tp
            )

            measurement.setMaxDistance(kalman_max_dis[i_z_sorted])
            measurement.setDetId(int(hit_detid[i_z_sorted]))
            measurement.setHitId(int(hitID))
            hitID += 1
            tp.addRawMeasurement(measurement)
            theTrack.insertPoint(tp)

        if not theTrack.checkConsistency():
            theTrack.Delete()
            return False

        self.kalman_fitter.processTrack(theTrack)
        fitStatus = theTrack.getFitStatus()

        theTrack.SetUniqueID(self.track_type)
        if fitStatus.isFitConverged():
            if self.genfitTrack:
                self.kalman_tracks.Add(theTrack)
            else:
                this_track = ROOT.sndRecoTrack(theTrack)
                pointTimes = ROOT.std.vector(ROOT.std.vector('float'))()
                for n, i_z_sorted in enumerate(hit_z.argsort()):
                    t_per_hit = []
                    for ch in range(len(hit_time)):
                        if hit_time[ch][i_z_sorted] != None:
                            t_per_hit.append(hit_time[ch][i_z_sorted])
                    pointTimes.push_back(t_per_hit)
                this_track.setRawMeasTimes(pointTimes)
                this_track.setTrackType(self.track_type)
                this_track_TCA = self.kalman_tracks.ConstructedAt(self.kalman_tracks.GetEntries())
                ROOT.std.swap(this_track, this_track_TCA)
                theTrack.Delete()
            return True
        else:
            theTrack.Delete()
            return False

    def exec_dimuon_pairwise(self, hit_collection, triplet_condition_system):
        """Joint pairwise dimuon track identification and selective Kalman fitting."""
        triplet_hits_horizontal = np.logical_and(~hit_collection["vert"],
                                                 np.isin(hit_collection["system"], triplet_condition_system))
        triplet_hits_vertical = np.logical_and(hit_collection["vert"],
                                               np.isin(hit_collection["system"], triplet_condition_system))

        n_planes_ZY = numPlanesHit(hit_collection["system"][triplet_hits_horizontal],
                                   hit_collection["detectorID"][triplet_hits_horizontal])
        n_planes_ZX = numPlanesHit(hit_collection["system"][triplet_hits_vertical],
                                   hit_collection["detectorID"][triplet_hits_vertical])
        if n_planes_ZY < self.min_planes_hit or n_planes_ZX < self.min_planes_hit:
            return

        muon_hits_horizontal = np.logical_and(~hit_collection["vert"], np.isin(hit_collection["system"], [1, 2, 3]))
        muon_hits_vertical = np.logical_and(hit_collection["vert"], np.isin(hit_collection["system"], [1, 2, 3]))

        ZY = np.column_stack([hit_collection["pos"][2][muon_hits_horizontal],
                              hit_collection["pos"][1][muon_hits_horizontal]])
        d_ZY = np.column_stack([hit_collection["d"][2][muon_hits_horizontal],
                                hit_collection["d"][1][muon_hits_horizontal]])

        ZX = np.column_stack([hit_collection["pos"][2][muon_hits_vertical],
                              hit_collection["pos"][0][muon_hits_vertical]])
        d_ZX = np.column_stack([hit_collection["d"][2][muon_hits_vertical],
                                hit_collection["d"][0][muon_hits_vertical]])

        is_scaled = False
        self.h_ZY.fit_randomize(ZY, d_ZY, self.n_random, is_scaled, self.draw)
        self.h_ZX.fit_randomize(ZX, d_ZX, self.n_random, is_scaled, self.draw)

        peaks_x = self.h_ZX.find_peaks(footprint_size=5, min_votes=0.5, max_peaks=15,
                                      max_angle=self.max_angle, target_window=self.x_area, z_target=self.z_plane)
        peaks_y = self.h_ZY.find_peaks(footprint_size=5, min_votes=0.5, max_peaks=15,
                                      max_angle=self.max_angle, target_window=self.y_area, z_target=self.z_plane)
        if len(peaks_x) < 2 or len(peaks_y) < 2:
            return

        tol = self.tolerance

        # 1. Form pairs in ZX (vertical hits)
        box_centers_v = np.dstack([hit_collection["pos"][2][hit_collection["vert"]],
                                   hit_collection["pos"][0][hit_collection["vert"]]])
        box_ds_v = np.dstack([hit_collection["d"][2][hit_collection["vert"]],
                              hit_collection["d"][0][hit_collection["vert"]]])
        sys_v = hit_collection["system"][hit_collection["vert"]]
        det_id_v = hit_collection["detectorID"][hit_collection["vert"]]
        ds_mask_v = (sys_v == 3)

        cands_x = []
        for p in peaks_x:
            if abs(p["slope"]) > self.max_angle:
                continue
            hits = hit_finder(p["slope"], p["intercept"], box_centers_v, box_ds_v, tol=tol)
            p_sys = sys_v[hits]
            p_dids = det_id_v[hits]
            if numPlanesHit(p_sys, p_dids) < self.min_planes_hit:
                continue
            ds_hits = hits[ds_mask_v[hits]]
            planes = set()
            for s, did in zip(p_sys, p_dids):
                if s == 0:
                    planes.add((0, did // 1000000))
                elif s == 2:
                    planes.add((2, (did % 10000) // 1000))
                elif s == 3:
                    planes.add((3, (did % 10000) // 1000))
            cands_x.append({
                "peak": p,
                "hits": hits,
                "planes": planes,
                "det_ids": set(p_dids),
                "ds_det_ids": set(det_id_v[ds_hits]),
            })

        if len(cands_x) < 2:
            return

        # 2. Candidate lines in ZY (horizontal hits)
        box_centers_h = np.dstack([hit_collection["pos"][2][~hit_collection["vert"]],
                                   hit_collection["pos"][1][~hit_collection["vert"]]])
        box_ds_h = np.dstack([hit_collection["d"][2][~hit_collection["vert"]],
                              hit_collection["d"][1][~hit_collection["vert"]]])
        sys_h = hit_collection["system"][~hit_collection["vert"]]
        det_id_h = hit_collection["detectorID"][~hit_collection["vert"]]
        ds_mask_h = (sys_h == 3)

        cands_y = []
        for p in peaks_y:
            if abs(p["slope"]) > self.max_angle:
                continue
            hits = hit_finder(p["slope"], p["intercept"], box_centers_h, box_ds_h, tol=tol)
            p_sys = sys_h[hits]
            p_dids = det_id_h[hits]
            if numPlanesHit(p_sys, p_dids) < self.min_planes_hit:
                continue
            ds_hits = hits[ds_mask_h[hits]]
            planes = set()
            for s, did in zip(p_sys, p_dids):
                if s == 0:
                    planes.add((0, did // 1000000))
                elif s == 2:
                    planes.add((2, (did % 10000) // 1000))
                elif s == 3:
                    planes.add((3, (did % 10000) // 1000))
            cands_y.append({
                "peak": p,
                "hits": hits,
                "planes": planes,
                "det_ids": set(p_dids),
                "ds_det_ids": set(det_id_h[ds_hits]),
            })

        if len(cands_y) < 2:
            return

        # 3. Search for the two Hough pairs simultaneously within the unified 8D Hough space
        candidates_8d = []
        for ix in range(len(cands_x)):
            c_x1 = cands_x[ix]
            p_x1 = c_x1["peak"]
            for jx in range(ix + 1, len(cands_x)):
                c_x2 = cands_x[jx]
                p_x2 = c_x2["peak"]
                d_angle_x = abs(p_x1["slope"] - p_x2["slope"])
                if not (self.min_opening_angle <= d_angle_x <= self.max_opening_angle):
                    continue

                shared_x = c_x1["det_ids"] & c_x2["det_ids"]
                unq_x1 = c_x1["ds_det_ids"] - shared_x
                unq_x2 = c_x2["ds_det_ids"] - shared_x
                pl_ux1 = len({(did % 10000) // 1000 for did in unq_x1})
                pl_ux2 = len({(did % 10000) // 1000 for did in unq_x2})
                if pl_ux1 < self.min_unique_planes or pl_ux2 < self.min_unique_planes:
                    continue

                denom_x = p_x1["slope"] - p_x2["slope"]
                z_cross_xz = -(p_x1["intercept"] - p_x2["intercept"]) / denom_x
                if not (self.zCross_min <= z_cross_xz <= self.zCross_max):
                    continue

                x1_ds3 = p_x1["slope"] * self.z_ds3 + p_x1["intercept"]
                x2_ds3 = p_x2["slope"] * self.z_ds3 + p_x2["intercept"]
                if abs(x1_ds3 - x2_ds3) > self.delta_zDS3_max:
                    continue

                score_x = p_x1["votes"] + p_x2["votes"] - 0.5 * len(shared_x)

                for iy in range(len(cands_y)):
                    c_y1 = cands_y[iy]
                    p_y1 = c_y1["peak"]
                    for jy in range(iy + 1, len(cands_y)):
                        c_y2 = cands_y[jy]
                        p_y2 = c_y2["peak"]
                        d_angle_y = abs(p_y1["slope"] - p_y2["slope"])
                        if not (self.min_opening_angle <= d_angle_y <= self.max_opening_angle):
                            continue

                        denom_y = p_y1["slope"] - p_y2["slope"]
                        z_cross_yz = -(p_y1["intercept"] - p_y2["intercept"]) / denom_y
                        if not (self.zCross_min <= z_cross_yz <= self.zCross_max):
                            continue

                        y1_ds3 = p_y1["slope"] * self.z_ds3 + p_y1["intercept"]
                        y2_ds3 = p_y2["slope"] * self.z_ds3 + p_y2["intercept"]
                        if abs(y1_ds3 - y2_ds3) > self.delta_zDS3_max:
                            continue

                        delta_z_cross = abs(z_cross_xz - z_cross_yz)
                        if delta_z_cross > self.delta_zCross_max:
                            continue

                        shared_y = c_y1["det_ids"] & c_y2["det_ids"]
                        unq_y1 = c_y1["ds_det_ids"] - shared_y
                        unq_y2 = c_y2["ds_det_ids"] - shared_y
                        pl_uy1 = len({(did % 10000) // 1000 for did in unq_y1})
                        pl_uy2 = len({(did % 10000) // 1000 for did in unq_y2})
                        if pl_uy1 < self.min_unique_planes or pl_uy2 < self.min_unique_planes:
                            continue

                        # Overlap of physical detector planes between projections
                        # Permutation 0: Track 1 = (x1, y1), Track 2 = (x2, y2)
                        overlap_p0 = len(c_x1["planes"] & c_y1["planes"]) + len(c_x2["planes"] & c_y2["planes"])
                        # Permutation 1: Track 1 = (x1, y2), Track 2 = (x2, y1)
                        overlap_p1 = len(c_x1["planes"] & c_y2["planes"]) + len(c_x2["planes"] & c_y1["planes"])

                        # Vote difference balance
                        vdiff_p0 = abs(p_x1["votes"] - p_y1["votes"]) + abs(p_x2["votes"] - p_y2["votes"])
                        vdiff_p1 = abs(p_x1["votes"] - p_y2["votes"]) + abs(p_x2["votes"] - p_y1["votes"])

                        if overlap_p0 > overlap_p1:
                            perm = 0
                        elif overlap_p1 > overlap_p0:
                            perm = 1
                        else:
                            perm = 0 if vdiff_p0 <= vdiff_p1 else 1

                        match_bonus = (overlap_p0 - 0.1 * vdiff_p0) if perm == 0 else (overlap_p1 - 0.1 * vdiff_p1)
                        score_y = p_y1["votes"] + p_y2["votes"] - 0.5 * len(shared_y)
                        score_8d = score_x + score_y + match_bonus

                        if perm == 0:
                            t1_x, t1_y = c_x1["hits"], c_y1["hits"]
                            t2_x, t2_y = c_x2["hits"], c_y2["hits"]
                            t1_x_alt, t1_y_alt = c_x1["hits"], c_y2["hits"]
                            t2_x_alt, t2_y_alt = c_x2["hits"], c_y1["hits"]
                        else:
                            t1_x, t1_y = c_x1["hits"], c_y2["hits"]
                            t2_x, t2_y = c_x2["hits"], c_y1["hits"]
                            t1_x_alt, t1_y_alt = c_x1["hits"], c_y1["hits"]
                            t2_x_alt, t2_y_alt = c_x2["hits"], c_y2["hits"]

                        candidates_8d.append({
                            "score_8d": score_8d,
                            "t1_x": t1_x, "t1_y": t1_y,
                            "t2_x": t2_x, "t2_y": t2_y,
                            "t1_x_alt": t1_x_alt, "t1_y_alt": t1_y_alt,
                            "t2_x_alt": t2_x_alt, "t2_y_alt": t2_y_alt,
                            "z_cross_xz": z_cross_xz,
                            "z_cross_yz": z_cross_yz,
                            "delta_zCross": delta_z_cross,
                            "x1_ds3": x1_ds3,
                            "x2_ds3": x2_ds3,
                            "y1_ds3": y1_ds3,
                            "y2_ds3": y2_ds3,
                            "delta_x_ds3": abs(x1_ds3 - x2_ds3),
                            "delta_y_ds3": abs(y1_ds3 - y2_ds3),
                        })

        if not candidates_8d:
            return

        candidates_8d.sort(key=lambda c: -c["score_8d"])

        # 4. Fit Kalman tracks: attempt top 8D candidates until both tracks converge
        for cand in candidates_8d[:5]:
            n_init = self.kalman_tracks.GetEntries()
            ok1 = self.build_and_fit_kalman_track(cand["t1_x"], cand["t1_y"], hit_collection)
            ok2 = self.build_and_fit_kalman_track(cand["t2_x"], cand["t2_y"], hit_collection)
            if ok1 and ok2:
                return

            while self.kalman_tracks.GetEntries() > n_init:
                self.kalman_tracks.RemoveAt(self.kalman_tracks.GetEntries() - 1)
                self.kalman_tracks.Compress()

            ok1_alt = self.build_and_fit_kalman_track(cand["t1_x_alt"], cand["t1_y_alt"], hit_collection)
            ok2_alt = self.build_and_fit_kalman_track(cand["t2_x_alt"], cand["t2_y_alt"], hit_collection)
            if ok1_alt and ok2_alt:
                return

            while self.kalman_tracks.GetEntries() > n_init:
                self.kalman_tracks.RemoveAt(self.kalman_tracks.GetEntries() - 1)
                self.kalman_tracks.Compress()

        # Fallback: fit best 8D candidate with preferred permutation
        best = candidates_8d[0]
        self.build_and_fit_kalman_track(best["t1_x"], best["t1_y"], hit_collection)
        self.build_and_fit_kalman_track(best["t2_x"], best["t2_y"], hit_collection)

    def late_ds_hit_indices(self):
        """Indices of valid DS hits outside the time window (ds_time_window, ds_time_ref_rank).

        A hit's time is the earliest of its recorded SiPM times (only channels that have a time;
        indexing GetAllTimes()[ch] would return 0 for a missing channel). Data times are in TDC
        clock cycles and are converted to ns. The reference is the ds_time_ref_rank-th earliest DS
        hit time; hits later than reference + ds_time_window are dropped. Hits without a time are kept.
        """
        hit_t = {}
        for i_hit, hit in enumerate(self.MuFilterHits):
            if not hit.isValid() or hit.GetSystem() != 3:
                continue
            times = [t for _, t in hit.GetAllTimes()]
            if times:
                hit_t[i_hit] = min(times) if self.isMC else min(times) * 6.25
        if not hit_t:
            return set()
        ordered = sorted(hit_t.values())
        t_ref = ordered[min(max(self.ds_time_ref_rank, 1), len(ordered)) - 1]
        return {i for i, t in hit_t.items() if t > t_ref + self.ds_time_window}

    def Exec(self, opt) :
        self.kalman_tracks.Clear('C')

        # Set scaling in case task is run seperately from other tracking tasks
        if self.scale>1 and self.standalone:
           if ROOT.gRandom.Rndm() > 1.0/self.scale: return

        self.events_run += 1
        hit_collection = {"pos" : [[], [], []],
                          "d" : [[], [], []],
                          "vert" : [],
                          "index" : [],
                          "system" : [],
                          "detectorID" : [],
                          "B" : [[], [], []],
                          "time": [],
                          "mask": []}

        late_ds_hits = self.late_ds_hit_indices() if getattr(self, "ds_time_window", 0.0) > 0 else set()

        if ("us" in self.hits_to_fit) or ("ds" in self.hits_to_fit) or ("ve" in self.hits_to_fit) :
            # Loop through muon filter hits
            for i_hit, muFilterHit in enumerate(self.MuFilterHits) :
                if not muFilterHit.isValid():
                    continue
                if i_hit in late_ds_hits:
                    continue
                # Don't use veto for fitting
                if muFilterHit.GetSystem() == 1 :
                    if "ve" not in self.hits_to_fit :
                        continue
                elif muFilterHit.GetSystem() == 2 :
                    if "us" not in self.hits_to_fit :
                        continue
                elif muFilterHit.GetSystem() == 3 :
                    if "ds" not in self.hits_to_fit :
                        continue
                else :
                    if self.logger.IsLogNeeded(ROOT.fair.Severity.warn):
                       print("WARNING! Unknown MuFilter system!!")

                self.mufiDet.GetPosition(muFilterHit.GetDetectorID(), self.a, self.b)

                hit_collection["pos"][0].append(self.a.X())
                hit_collection["pos"][1].append(self.a.Y())
                hit_collection["pos"][2].append(self.a.Z())

                hit_collection["B"][0].append(self.b.X())
                hit_collection["B"][1].append(self.b.Y())
                hit_collection["B"][2].append(self.b.Z())

                hit_collection["vert"].append(muFilterHit.isVertical())
                hit_collection["system"].append(muFilterHit.GetSystem())

                hit_collection["d"][0].append(self.MuFilter_ds_dx)
                hit_collection["d"][2].append(self.MuFilter_ds_dz)

                hit_collection["index"].append(i_hit)

                hit_collection["detectorID"].append(muFilterHit.GetDetectorID())
                hit_collection["mask"].append(False)

                times = []
                # Downstream
                if muFilterHit.GetSystem() == 3 :
                    hit_collection["d"][1].append(self.MuFilter_ds_dx)
                    for ch in range(self.MuFilter_ds_nSiPMs_hor):
                        if muFilterHit.isVertical() and ch==self.MuFilter_ds_nSiPMs_vert: break
                        if self.isMC:
                          times.append(muFilterHit.GetAllTimes()[ch]) #already in ns
                        else: times.append(muFilterHit.GetAllTimes()[ch]*6.25) #tdc2ns
                # Upstream
                else :
                    hit_collection["d"][1].append(self.MuFilter_us_dy)
                    for ch in range(self.MuFilter_us_nSiPMs):
                        if self.isMC:
                           times.append(muFilterHit.GetAllTimes()[ch]) #already in ns
                        else: times.append(muFilterHit.GetAllTimes()[ch]*6.25) #tdc2ns
                hit_collection["time"].append(times)

        if "sf" in self.hits_to_fit :
            if self.Scifi_meas:
               # Make scifi clusters
               self.clusScifi.Clear()
               self.scifiCluster()

               # Loop through scifi clusters
               for i_clust, scifiCl in enumerate(self.clusScifi) :
                   scifiCl.GetPosition(self.a,self.b)

                   hit_collection["pos"][0].append(self.a.X())
                   hit_collection["pos"][1].append(self.a.Y())
                   hit_collection["pos"][2].append(self.a.Z())

                   hit_collection["B"][0].append(self.b.X())
                   hit_collection["B"][1].append(self.b.Y())
                   hit_collection["B"][2].append(self.b.Z())

                   # take the cluster size as the active area size
                   hit_collection["d"][0].append(scifiCl.GetN()*self.Scifi_dx)
                   hit_collection["d"][1].append(scifiCl.GetN()*self.Scifi_dy)
                   hit_collection["d"][2].append(self.Scifi_dz)

                   if int(scifiCl.GetFirst()/100000)%10==1:
                      hit_collection["vert"].append(True)
                   else: hit_collection["vert"].append(False)
                   hit_collection["index"].append(i_clust)

                   hit_collection["system"].append(0)
                   hit_collection["detectorID"].append(scifiCl.GetFirst())
                   hit_collection["mask"].append(False)

                   times = []
                   if self.isMC : times.append(scifiCl.GetTime()/6.25) # for MC, hit time is in ns. Then for MC Scifi cluster time one has to divide by tdc2ns
                   else: times.append(scifiCl.GetTime()) # already in ns
                   hit_collection["time"].append(times)

            else:
                 if self.hits_for_triplet == 'sf' and self.hits_to_fit == 'sf':
                   # Loop through scifi hits and count hits per projection and plane
                   N_plane_ZY = {1:0, 2:0, 3:0, 4:0, 5:0}
                   N_plane_ZX = {1:0, 2:0, 3:0, 4:0, 5:0}
                   for scifiHit in self.ScifiHits:
                      if not scifiHit.isValid(): continue
                      if scifiHit.isVertical():
                         N_plane_ZX[scifiHit.GetStation()] += 1
                      else:
                         N_plane_ZY[scifiHit.GetStation()] += 1
                   if self.mask_plane:
                      mask_plane_ZY = []
                      mask_plane_ZX = []
                      # sorting
                      N_plane_ZY = dict(sorted(N_plane_ZY.items(), key=lambda item: item[1], reverse = True))
                      N_plane_ZX = dict(sorted(N_plane_ZX.items(), key=lambda item: item[1], reverse = True))
                      # count planes with hits
                      n_zx = self.Scifi_nPlanes - list(N_plane_ZX.values()).count(0)
                      n_zy = self.Scifi_nPlanes - list(N_plane_ZY.values()).count(0)
                      # check with min number of hit planes
                      if n_zx < self.min_planes_hit or n_zy < self.min_planes_hit: return
                      # mask busiest planes until there are at least 3 planes with hits left
                      for ii in range(n_zx-self.min_planes_hit):
                          if list(N_plane_ZX.values())[ii] > self.Nhits_per_plane:
                             mask_plane_ZX.append(list(N_plane_ZX.keys())[ii])
                      for ii in range(n_zy-self.min_planes_hit):
                          if list(N_plane_ZY.values())[ii] > self.Nhits_per_plane:
                             mask_plane_ZY.append(list(N_plane_ZY.keys())[ii])

                 # Loop through scifi hits
                 for i_hit, scifiHit in enumerate(self.ScifiHits) :
                     if not scifiHit.isValid(): continue
                     self.scifiDet.GetSiPMPosition(scifiHit.GetDetectorID(), self.a, self.b)
                     hit_collection["pos"][0].append(self.a.X())
                     hit_collection["pos"][1].append(self.a.Y())
                     hit_collection["pos"][2].append(self.a.Z())

                     hit_collection["B"][0].append(self.b.X())
                     hit_collection["B"][1].append(self.b.Y())
                     hit_collection["B"][2].append(self.b.Z())

                     hit_collection["d"][0].append(self.Scifi_dx)
                     hit_collection["d"][1].append(self.Scifi_dy)
                     hit_collection["d"][2].append(self.Scifi_dz)

                     hit_collection["vert"].append(scifiHit.isVertical())
                     hit_collection["index"].append(i_hit)

                     hit_collection["system"].append(0)

                     hit_collection["detectorID"].append(scifiHit.GetDetectorID())

                     if self.hits_for_triplet == 'sf' and self.hits_to_fit == 'sf' and self.mask_plane:
                       if (scifiHit.isVertical()==0 and scifiHit.GetStation() in mask_plane_ZY) or (scifiHit.isVertical() and scifiHit.GetStation() in mask_plane_ZX):
                          hit_collection["mask"].append(True)
                       else: hit_collection["mask"].append(False)
                     else:
                          hit_collection["mask"].append(False)

                     times = []

                     if self.isMC : times.append(scifiHit.GetTime()) # already in ns
                     else: times.append(scifiHit.GetTime()*6.25) #tdc2ns
                     hit_collection["time"].append(times)

        # If no hits, return
        if len(hit_collection['pos'][0])==0: return

        # Make the hit collection numpy arrays.
        for key, item in hit_collection.items() :
            if key == 'vert' :
                this_dtype = np.bool_
            elif key == 'mask' :
                this_dtype = np.bool_
            elif key == "index" or key == "system" or key == "detectorID" :
                this_dtype = np.int32
            elif key != 'time' :
                this_dtype = np.float32
            if key== 'time':
               length = max(map(len, item))
               hit_collection[key] = np.stack(np.array([xi+[None]*(length-len(xi)) for xi in item]), axis = 1)
            else: hit_collection[key] = np.array(item, dtype = this_dtype)

        # Useful for later
        triplet_condition_system = []
        if "sf" in self.hits_for_triplet :
            triplet_condition_system.append(0)
        if "ve" in self.hits_for_triplet :
            triplet_condition_system.append(1)
        if "us" in self.hits_for_triplet :
            triplet_condition_system.append(2)
        if "ds" in self.hits_for_triplet :
            triplet_condition_system.append(3)

        # Reconstruct muons until there are not enough hits in downstream muon filter
        if self.tracking_case == 'dimuon_DS':
            self.exec_dimuon_pairwise(hit_collection, triplet_condition_system)
            return

        for i_muon in range(self.max_reco_muons) :

            triplet_hits_horizontal = np.logical_and( ~hit_collection["vert"],
                                                      np.isin(hit_collection["system"], triplet_condition_system) )
            triplet_hits_vertical = np.logical_and( hit_collection["vert"],
                                                    np.isin(hit_collection["system"], triplet_condition_system) )

            n_planes_ZY = numPlanesHit(hit_collection["system"][triplet_hits_horizontal],
                                       hit_collection["detectorID"][triplet_hits_horizontal])
            if n_planes_ZY < self.min_planes_hit :
                break

            n_planes_ZX = numPlanesHit(hit_collection["system"][triplet_hits_vertical],
                                       hit_collection["detectorID"][triplet_hits_vertical])
            if n_planes_ZX < self.min_planes_hit :
                break

            # Get hits in hough transform format
            muon_hits_horizontal = np.logical_and( np.logical_and( ~hit_collection["vert"], ~hit_collection["mask"]),
                                                   np.isin(hit_collection["system"], [1, 2, 3]))
            muon_hits_vertical = np.logical_and( np.logical_and( hit_collection["vert"], ~hit_collection["mask"]),
                                                 np.isin(hit_collection["system"], [1, 2, 3]))
            scifi_hits_horizontal = np.logical_and( np.logical_and( ~hit_collection["vert"], ~hit_collection["mask"]),
                                                    np.isin(hit_collection["system"], [0]))
            scifi_hits_vertical = np.logical_and( np.logical_and( hit_collection["vert"], ~hit_collection["mask"]),
                                                  np.isin(hit_collection["system"], [0]))


            ZY = np.dstack([np.concatenate([np.tile(hit_collection["pos"][2][muon_hits_horizontal], self.muon_weight),
                                            hit_collection["pos"][2][scifi_hits_horizontal]]),
                            np.concatenate([np.tile(hit_collection["pos"][1][muon_hits_horizontal], self.muon_weight),
                                            hit_collection["pos"][1][scifi_hits_horizontal]])])[0]

            d_ZY = np.dstack([np.concatenate([np.tile(hit_collection["d"][2][muon_hits_horizontal], self.muon_weight),
                                              hit_collection["d"][2][scifi_hits_horizontal]]),
                              np.concatenate([np.tile(hit_collection["d"][1][muon_hits_horizontal], self.muon_weight),
                                              hit_collection["d"][1][scifi_hits_horizontal]])])[0]

            ZX = np.dstack([np.concatenate([np.tile(hit_collection["pos"][2][muon_hits_vertical], self.muon_weight),
                                            hit_collection["pos"][2][scifi_hits_vertical]]),
                            np.concatenate([np.tile(hit_collection["pos"][0][muon_hits_vertical], self.muon_weight),
                                            hit_collection["pos"][0][scifi_hits_vertical]])])[0]

            d_ZX = np.dstack([np.concatenate([np.tile(hit_collection["d"][2][muon_hits_vertical], self.muon_weight),
                                              hit_collection["d"][2][scifi_hits_vertical]]),
                              np.concatenate([np.tile(hit_collection["d"][0][muon_hits_vertical], self.muon_weight),
                                              hit_collection["d"][0][scifi_hits_vertical]])])[0]

            is_scaled = False
            ZY_hough = self.h_ZY.fit_randomize(ZY, d_ZY, self.n_random, is_scaled, self.draw)
            ZX_hough = self.h_ZX.fit_randomize(ZX, d_ZX, self.n_random, is_scaled, self.draw)

            tol = self.tolerance
            # Special treatment for events with low hit occupancy - increase tolerance
            # For Scifi-only tracks
            if len(hit_collection["detectorID"]) <= self.max_n_Scifi_hits  and self.hits_for_triplet == 'sf' and self.hits_to_fit == 'sf' :
               # as there are masked Scifi planes, make sure to use hit counts before the masking
               if max(N_plane_ZX.values()) <= self.max_n_hits_plane  and max(N_plane_ZY.values()) <= self.max_n_hits_plane :
                  tol = 5*self.tolerance
            # for DS-only tracks#
            if self.hits_for_triplet == 'ds' and self.hits_to_fit == 'ds' and self.tracking_case != 'dimuon_DS' :
               # Loop through hits and count hits per projection and plane
               N_plane_ZY = {0:0, 1:0, 2:0, 3:0}
               N_plane_ZX = {0:0, 1:0, 2:0, 3:0}
               for item in range(len(hit_collection["detectorID"])):
                   if hit_collection["vert"][item]: N_plane_ZX[(hit_collection["detectorID"][item]%10000)//1000] += 1
                   else: N_plane_ZY[(hit_collection["detectorID"][item]%10000)//1000] += 1
               if max(N_plane_ZX.values()) <= self.max_n_hits_plane and max(N_plane_ZY.values()) <= self.max_n_hits_plane :
                  tol = 3*self.tolerance

            # Check if track intersects minimum number of hits in each plane.
            track_hits_for_triplet_ZY = hit_finder(ZY_hough[0], ZY_hough[1],
                                                   np.dstack([hit_collection["pos"][2][triplet_hits_horizontal],
                                                              hit_collection["pos"][1][triplet_hits_horizontal]]),
                                                   np.dstack([hit_collection["d"][2][triplet_hits_horizontal],
                                                              hit_collection["d"][1][triplet_hits_horizontal]]), tol)

            track_hits_for_triplet_ZX = hit_finder(ZX_hough[0], ZX_hough[1],
                                                   np.dstack([hit_collection["pos"][2][triplet_hits_vertical],
                                                              hit_collection["pos"][0][triplet_hits_vertical]]),
                                                   np.dstack([hit_collection["d"][2][triplet_hits_vertical],
                                                              hit_collection["d"][0][triplet_hits_vertical]]), tol)

            n_planes_hit_ZY = numPlanesHit(hit_collection["system"][triplet_hits_horizontal][track_hits_for_triplet_ZY],
                                           hit_collection["detectorID"][triplet_hits_horizontal][track_hits_for_triplet_ZY])

            n_planes_hit_ZX = numPlanesHit(hit_collection["system"][triplet_hits_vertical][track_hits_for_triplet_ZX],
                                           hit_collection["detectorID"][triplet_hits_vertical][track_hits_for_triplet_ZX])

            # For failed SciFi track fits, in events with little hit activity, try using less Hough-space bins
            if (self.hits_to_fit == 'sf' and len(hit_collection["detectorID"]) <= self.max_n_Scifi_hits and \
                (n_planes_hit_ZY < self.min_planes_hit or n_planes_hit_ZX < self.min_planes_hit)):

                is_scaled = True
                ZY_hough = self.h_ZY.fit_randomize(ZY, d_ZY, self.n_random, is_scaled, self.draw)
                ZX_hough = self.h_ZX.fit_randomize(ZX, d_ZX, self.n_random, is_scaled, self.draw)

                # Check if track intersects minimum number of hits in each plane.
                track_hits_for_triplet_ZY = hit_finder(ZY_hough[0], ZY_hough[1],
                                                np.dstack([hit_collection["pos"][2][triplet_hits_horizontal],
                                                           hit_collection["pos"][1][triplet_hits_horizontal]]),
                                                np.dstack([hit_collection["d"][2][triplet_hits_horizontal],
                                                           hit_collection["d"][1][triplet_hits_horizontal]]), tol)

                n_planes_hit_ZY = numPlanesHit(hit_collection["system"][triplet_hits_horizontal][track_hits_for_triplet_ZY],
                                               hit_collection["detectorID"][triplet_hits_horizontal][track_hits_for_triplet_ZY])
                if n_planes_hit_ZY < self.min_planes_hit:
                   break

                track_hits_for_triplet_ZX = hit_finder(ZX_hough[0], ZX_hough[1],
                                                np.dstack([hit_collection["pos"][2][triplet_hits_vertical],
                                                           hit_collection["pos"][0][triplet_hits_vertical]]),
                                                np.dstack([hit_collection["d"][2][triplet_hits_vertical],
                                                           hit_collection["d"][0][triplet_hits_vertical]]), tol)
                n_planes_hit_ZX = numPlanesHit(hit_collection["system"][triplet_hits_vertical][track_hits_for_triplet_ZX],
                                               hit_collection["detectorID"][triplet_hits_vertical][track_hits_for_triplet_ZX])

            if n_planes_hit_ZY < self.min_planes_hit or n_planes_hit_ZX < self.min_planes_hit:
               break

#                print("Found {0} downstream ZX planes associated to muon track".format(n_planes_ds_ZX))
#                print("Found {0} downstream ZY planes associated to muon track".format(n_planes_ds_ZY))

            # This time with all the hits, not just triplet condition.
            track_hits_ZY = hit_finder(ZY_hough[0], ZY_hough[1],
                                       np.dstack([hit_collection["pos"][2][~hit_collection["vert"]],
                                                  hit_collection["pos"][1][~hit_collection["vert"]]]),
                                       np.dstack([hit_collection["d"][2][~hit_collection["vert"]],
                                                  hit_collection["d"][1][~hit_collection["vert"]]]), tol)

            track_hits_ZX = hit_finder(ZX_hough[0], ZX_hough[1],
                                       np.dstack([hit_collection["pos"][2][hit_collection["vert"]],
                                                  hit_collection["pos"][0][hit_collection["vert"]]]),
                                       np.dstack([hit_collection["d"][2][hit_collection["vert"]],
                                                  hit_collection["d"][0][hit_collection["vert"]]]), tol)
            # Onto Kalman fitter (based on SndlhcTracking.py)
            self.build_and_fit_kalman_track(track_hits_ZX, track_hits_ZY, hit_collection)

            # Remove track hits and try to find an additional track
            # Find array index to be removed
            index_to_remove_ZX = np.where(np.in1d(hit_collection["detectorID"], hit_collection["detectorID"][hit_collection["vert"]][track_hits_ZX]))[0]
            index_to_remove_ZY = np.where(np.in1d(hit_collection["detectorID"], hit_collection["detectorID"][~hit_collection["vert"]][track_hits_ZY]))[0]

            index_to_remove = np.concatenate([index_to_remove_ZX, index_to_remove_ZY])

            # Remove dictionary entries
            for key in hit_collection.keys() :
                if len(hit_collection[key].shape) == 1 :
                    hit_collection[key] = np.delete(hit_collection[key], index_to_remove)
                elif len(hit_collection[key].shape) == 2 :
                    hit_collection[key] = np.delete(hit_collection[key], index_to_remove, axis = 1)
                else :
                    raise Exception("Wrong number of dimensions found when deleting hits in iterative muon identification algorithm.")

    def FinishTask(self) :
        print("Processed" ,self.events_run)
        if not self.genfitTrack : self.kalman_tracks.Delete()
        else : pass

    # this is a copy on SndlhcTracking function with small adjustments in event object names to make it work here
    # FIXME Should find a way to use this function straight from the SndlhcTracking!
    def scifiCluster(self):
       clusters = []
       hitDict = {}
       for k in range(self.ScifiHits.GetEntries()):
            d = self.ScifiHits[k]
            if not d.isValid(): continue
            hitDict[d.GetDetectorID()] = k
       hitList = list(hitDict.keys())
       if len(hitList)>0:
              hitList.sort()
              tmp = [ hitList[0] ]
              cprev = hitList[0]
              ncl = 0
              last = len(hitList)-1
              hitvector = ROOT.std.vector("sndScifiHit*")()
              for i in range(len(hitList)):
                   if i==0 and len(hitList)>1: continue
                   c=hitList[i]
                   neighbour = False
                   if (c-cprev)==1:    # does not account for neighbours across sipms
                        neighbour = True
                        tmp.append(c)
                   if not neighbour  or c==hitList[last]:
                        first = tmp[0]
                        N = len(tmp)
                        hitvector.clear()
                        for aHit in tmp: hitvector.push_back( self.ScifiHits[hitDict[aHit]])
                        aCluster = ROOT.sndCluster(first,N,hitvector,self.scifiDet,False)
                        clusters.append(aCluster)
                        if c!=hitList[last]:
                             ncl+=1
                             tmp = [c]
                        elif not neighbour :   # save last channel
                            hitvector.clear()
                            hitvector.push_back(self.ScifiHits[hitDict[c]])
                            aCluster = ROOT.sndCluster(c,1,hitvector,self.scifiDet,False)
                            clusters.append(aCluster)
                   cprev = c
       self.clusScifi.Delete()
       for c in clusters:
            self.clusScifi.Add(c)
