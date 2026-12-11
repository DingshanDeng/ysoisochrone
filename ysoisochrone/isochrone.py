#!/usr/bin/env python
# -*- coding: utf-8 -*-
# author: Dingshan Deng @ SETI Institute
# contact: ddeng@seti.org
# created: 01/14/2025

import os
import scipy.io
# from scipy.interpolate import griddata
from ysoisochrone import utils
from ysoisochrone import registry

class Isochrone:
    """
    Isochrone class for setting up log_age, masses, and logtlogl attributes
    now it works for Baraffe and Feiden tracks.

    Args:
    
        data_dir: [str, optional]
            Directory where the isochrone data files are stored. Default is a folder called 'isochrone_data' under where you are running the code.

    Attributes:
    
        log_age: [array]
            Array of log(age) values.
        masses: [array]
            Array of mass values.
        logtlogl: [array]
            Array of log(T) and log(L) values for the evolutionary tracks.
    """

    # Printed once per Python session the first time the PARSEC v2.0 grid is loaded, so
    # users know the default changed to the 2025 release without spamming derive_* loops.
    _parsec_v2p0_release_notice_shown = False

    # Printed once per Python session the first time the ATMO 2020 grid is loaded.
    _atmo2020_notice_shown = False
    # combined grids built from other grids, cached per data_dir for the Python session
    _combined_grid_cache = {}

    def __init__(self, data_dir=None):
        """
        Initialize Isochrone object.

        Args:
            data_dir: [str or None]
                - None  → use the built-in isochrone matrices packaged
                        inside ysoisochrone/data.
                - path  → load isochrone matrices from this directory
                        (user-supplied custom matrices).
        """
        # self.data_dir = data_dir if data_dir else os.path.join(os.getcwd(), 'isochrones_data')
        
        if data_dir is None:
            # Use packaged built-in grids
            self.use_builtin = True
            self.data_dir = None          # Don't point to a local folder
        else:
            # User-specified directory
            self.use_builtin = False
            self.data_dir = data_dir

        self.log_age = None
        self.masses = None
        self.logtlogl = None
        self.track_type = None            # canonical name of the last set_tracks() call

    def grid_source_phrase(self):
        """Human-readable description of where the active grid was loaded from."""
        if self.track_type == "customize":
            return "using a user-specified isochrone matrix"
        if self.use_builtin:
            return "using the built-in isochrones"
        return f"using the isochrones in {self.data_dir}"

    def prepare_baraffe_tracks(self):
        """
        Prepares the Baraffe BHAC15 tracks file by downloading it if necessary, reading the data,
        interpolating it into a meshgrid, and saving it as a .mat file.

        The method:
        1. Checks if the BHAC15 tracks file exists in the data directory.
        2. Downloads the file if it doesn't exist.
        3. Reads the file, creates a meshgrid for log_age and masses, and interpolates logtlogl data
           track by track (utils.create_meshgrid_trackwise; since v1.3.0). BHAC15 has only a few
           tracks below 0.03 Msun, where interpolating all points together made the grid wiggle.
        4. Saves the resulting grid data to a .mat file.

        Args:

            None.

        Output:

            Saves the .mat file to the data directory.
        """

        # Define the paths
        input_file = os.path.join(self.data_dir, 'Baraffe2015', 'BHAC15_tracks+structure')
        output_mat_file = os.path.join(self.data_dir, 'Baraffe_AgeMassGrid_YSO_matrix.mat')

        # Check if the original BHAC15 data file exists, download if necessary
        if not os.path.exists(input_file):
            print(f"File not found: {input_file}. Downloading the file.")
            utils.download_baraffe_tracks(save_dir=self.data_dir)

        # Read the original BHAC15 tracks file
        data_points = utils.read_baraffe_file(input_file)

        # Create meshgrid and interpolate the data onto the grid, one track at a time
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid_trackwise(data_points)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")

        return 1

    def prepare_feiden_tracks(self):
        """
        Prepares the Feiden 2016 tracks file by downloading it if necessary, reading the data,
        interpolating it into a meshgrid, and saving it as a .mat file.

        The method:
        1. Checks if the Feiden2016_trk tracks file exists in the data directory.
        2. Downloads the file if it doesn't exist.
        3. Reads the file, creates a meshgrid for log_age and masses, and interpolates logtlogl data.
        4. Saves the resulting grid data to a .mat file.

        Args:
        
            None.

        Output:
        
            Saves the .mat file to the data directory.
        """

        # Define the paths
        input_file_dir = os.path.join(self.data_dir, 'Feiden2016_trk')
        output_mat_file = os.path.join(self.data_dir, 'Feiden_AgeMassGrid_YSO_matrix.mat')

        # Check if the original feiden data file exists, download if necessary
        print('please make sure all the iso tracks for all the ages you are interested in are in the file dir, this code will not automatically check you included all of your tracks')
        if not os.path.exists(os.path.join(input_file_dir, 'all_GS98_p000_p0_y28_mlt1.884.tgz')):
            print(f"File not found: {input_file_dir}. Downloading the file.")
            utils.download_feiden_trk_tracks(save_dir=self.data_dir)

        # Read the original Feiden tracks file
        data_points = utils.read_feiden_trk_file(input_file_dir)

        # Create meshgrid and interpolate the data onto the grid
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid(data_points)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")
        
        return 1
    
    
    def prepare_parsecv1p2_tracks(self):
        """
        Prepares the PARSEC v1.2 tracks file by downloading it if necessary, reading the data,
        interpolating it into a meshgrid, and saving it as a .mat file.

        The method:
        1. Checks if the PARSEC v1.2 tracks file exists in the data directory.
        2. Downloads the file if it doesn't exist.
        3. Reads the file, creates a meshgrid for log_age and masses, and interpolates logtlogl data.
        4. Saves the resulting grid data to a .mat file.

        Args:
        
            None.

        Output:
        
            Saves the .mat file to the data directory.
        """
        
        # Define the paths
        input_file_dir = os.path.join(self.data_dir, 'PARSECv1p2')
        output_mat_file = os.path.join(self.data_dir, 'PARSECv1p2_AgeMassGrid_YSO_matrix.mat')

        # Check if the original data file exists, download if necessary
        print('please make sure all the iso tracks for all the ages you are interested in are in the file dir, this code will not automatically check you included all of your tracks')
        if not os.path.exists(os.path.join(input_file_dir, 'Z0.014Y0.273.tar.gz')):
            print(f"File not found: {input_file_dir}. Downloading the file.")
            utils.download_parsec_v1p2_tracks(save_dir=self.data_dir)

        # Read the original tracks file
        data_points = utils.read_parsec_v1p2_dat_file(os.path.join(input_file_dir, 'Z0.014Y0.273'))

        # Create meshgrid and interpolate the data onto the grid
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid(data_points)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")
        
        return 1
    
    
    def prepare_parsecv2p0_tracks(self):
        """
        Prepares the PARSEC v2.0 (2025 release) tracks file by downloading it if necessary,
        reading the data, interpolating it into a meshgrid, and saving it as a .mat file.

        The method:
        1. Checks if the PARSEC v2.0 tracks file exists in the data directory.
        2. Downloads the file if it doesn't exist.
        3. Reads the file, creates a meshgrid for log_age and masses, and interpolates logtlogl data.
        4. Saves the resulting grid data to a .mat file.

        Args:
        
            None.

        Output:
        
            Saves the .mat file to the data directory.
        """
        
        # Define the paths
        input_file_dir = os.path.join(self.data_dir, 'PARSECv2p0')
        output_mat_file = os.path.join(self.data_dir, 'PARSECv2p0_AgeMassGrid_YSO_matrix.mat')

        # Check if the original data file exists, download if necessary
        print('please make sure all the iso tracks for all the ages you are interested in are in the file dir, this code will not automatically check you included all of your tracks')
        # Note: download_parsec_v2p0_tracks() saves the archive as 'PARSECv2p0_tracks.zip'
        # (see utils.py), so the existence check must use that name.
        if not os.path.exists(os.path.join(input_file_dir, 'PARSECv2p0_tracks.zip')):
            print(f"File not found: {input_file_dir}. Downloading the file.")
            utils.download_parsec_v2p0_tracks(save_dir=self.data_dir)

        # Read the original tracks file. The 2025 archive extracts flat, so the *.TAB
        # files sit directly in input_file_dir (no VAR_ROT0.00_SH_Z0.014_Y0.273/ subdir).
        data_points = utils.read_parsec_v2p0_tab_file(input_file_dir)

        # Create meshgrid and interpolate the data onto the grid
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid(data_points)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")
        
        return 1
    
    
    def prepare_mistv1p2_tracks(self):
        """
        Prepares the MIST v1.2 tracks file by downloading it if necessary, reading the data,
        interpolating it into a meshgrid, and saving it as a .mat file.

        The method:
        1. Checks if the MIST v1.2 tracks file exists in the data directory.
        2. Downloads the file if it doesn't exist.
        3. Reads the file, creates a meshgrid for log_age and masses, and interpolates logtlogl data.
        4. Saves the resulting grid data to a .mat file.

        Args:
        
            None.

        Output:
        
            Saves the .mat file to the data directory.
        """
        
        # Define the paths
        # input_file_dir = os.path.join(self.data_dir, 'MIST_v1p2_iso')
        input_file = os.path.join(self.data_dir, 'MIST_v1p2_iso', 'MIST_v1.2_vvcrit0.0_basic_isos', 'MIST_v1.2_feh_p0.00_afe_p0.0_vvcrit0.0_basic.iso')
        output_mat_file = os.path.join(self.data_dir, 'MIST_v1p2_AgeMassGrid_YSO_matrix.mat')

        # Check if the original feiden data file exists, download if necessary
        print('please make sure all the iso tracks for all the ages you are interested in are in the file dir, this code will not automatically check you included all of your tracks')
        if not os.path.exists(input_file):
            print(f"File not found: {input_file}. Downloading the file.")
            utils.download_mist_v1p2_iso_tracks(save_dir=self.data_dir)

        # Read the original tracks file
        data_points = utils.read_mist_v1p2_iso_file(input_file)

        # Create meshgrid and interpolate the data onto the grid
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid(data_points)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")
        
        return 1
    
    
    def prepare_atmo2020_tracks(self, chemistry='CEQ'):
        """
        Prepares the ATMO 2020 (Phillips et al. 2020) substellar tracks by downloading them if
        necessary, reading the data, interpolating them onto a meshgrid, and saving the grid
        as a .mat file.

        The method:
        1. Checks if the ATMO 2020 tracks exist in <data_dir>/ATMO2020/.
        2. Downloads the archive (42 MB) and extracts the tracks if they don't exist.
        3. Reads the tracks (Teff and L are the same for CEQ, NEQ_weak and NEQ_strong),
           creates a meshgrid for log_age and masses (up to 0.075 Msun), and interpolates
           logtlogl data.
        4. Saves the resulting grid data to a .mat file.

        Args:

            chemistry: [str, optional]
                Which set of track files to read: 'CEQ' (default), 'NEQ_weak' or 'NEQ_strong'.
                Teff and L are identical in all three, so the resulting grid is the same.

        Output:

            Saves the .mat file to the data directory.
        """

        # Define the paths
        input_dir = os.path.join(self.data_dir, 'ATMO2020')
        output_mat_file = os.path.join(self.data_dir, 'ATMO2020_AgeMassGrid_YSO_matrix.mat')

        # Check if the original tracks exist, download if necessary
        track_dir = os.path.join(input_dir, 'evolutionary_tracks', f'ATMO_{chemistry}', 'MKO_WISE_IRAC')
        if not os.path.isdir(track_dir):
            print(f"Tracks not found in {track_dir}. Downloading the ATMO 2020 archive (42 MB).")
            utils.download_atmo2020_tracks(save_dir=self.data_dir)

        # Read the original tracks
        data_points = utils.read_atmo2020_file(input_dir, chemistry=chemistry)

        # Create meshgrid and interpolate the data onto the grid
        masses_i, log_age_i, logtlogl_grid, _, _ = utils.create_meshgrid(
            data_points, max_mass=utils.ATMO2020_MAX_MASS)

        # Save the parsed data to a .mat file
        utils.save_as_mat(masses_i, log_age_i, logtlogl_grid, output_mat_file)
        print(f"File saved as: {output_mat_file}")

        return 1


    def load_baraffe2015_tracks(self):
        """
        Load Baraffe isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        Uses packaged built-in matrix by default, unless user provides a custom data_dir.
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the Baraffe tracks.
        masses: [array]
            Mass values from the Baraffe tracks.
        logtlogl: [array]
            Log T and Log L values from the Baraffe tracks.
        """
        # file_path = os.path.join(self.data_dir, 'Baraffe_AgeMassGrid.sav')
        # data = scipy.io.readsav(file_path)
        # self.masses = data['mass']
        # self.log_age = data['log_age']
        # self.logtlogl = data['logt_logl']
        
        # input_file = os.path.join(self.data_dir, 'Baraffe_AgeMassGrid_YSO_matrix.mat')
        # # Check if the original Baraffe 2015 data file exists, download if necessary
        # if not os.path.exists(input_file):
        #     self.prepare_baraffe_tracks()
        
        # data = scipy.io.loadmat(input_file)
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('Baraffe_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'Baraffe_AgeMassGrid_YSO_matrix.mat')

            if not os.path.exists(input_file):
                # Build from raw tracks if needed
                self.prepare_baraffe_tracks()

            data = scipy.io.loadmat(input_file)
             
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1

    def load_feiden2016_tracks(self):
        """
        Load Feiden isochrone tracks from .sav file and set log_age, masses, and logtlogl.

        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the Feiden tracks.
        masses: [array]
            Mass values from the Feiden tracks.
        logtlogl: [array]
            Log T and Log L values from the Feiden tracks.
        """
        # file_path = os.path.join(self.data_dir, 'Feiden_AgeMassGrid.sav')
        # data = scipy.io.readsav(file_path)
        # self.masses = data['mass']
        # self.log_age = data['log_age']
        # self.logtlogl = data['logt_logl']
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('Feiden_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'Feiden_AgeMassGrid_YSO_matrix.mat')
            # Check if the original Feiden 2016 data file exists, download if necessary
            if not os.path.exists(input_file):
                self.prepare_feiden_tracks()
            
            data = scipy.io.loadmat(input_file)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_feiden2016_magnetic_tracks(self):
        """
        Load Feiden isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. The original Feiden
        magnetic grids contain known issues at ages < 10 Myr, and a corrected
        version is provided in the ysoisochrone built-in matrices.
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the Feiden tracks.
        masses: [array]
            Mass values from the Feiden tracks.
        logtlogl: [array]
            Log T and Log L values from the Feiden tracks.
        """
        # file_path = os.path.join(self.data_dir, 'Feiden_AgeMassGrid.sav')
        # data = scipy.io.readsav(file_path)
        # self.masses = data['mass']
        # self.log_age = data['log_age']
        # self.logtlogl = data['logt_logl']
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('Feiden_B_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: Feiden magnetic tracks cannot be generated from the "
                "raw Feiden database because the original magnetic models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected magnetic tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('Feiden2016_magnetic')\n\n"
                "If you want to use your own customized magnetic grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/Feiden_B_AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_parsecv1p2_tracks(self):
        """
        Load PARSEC v1.2 isochrone tracks from .sav file and set log_age, masses, and logtlogl.

        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the PARSEC v1.2 tracks.
        masses: [array]
            Mass values from the PARSEC v1.2 tracks.
        logtlogl: [array]
            Log T and Log L values from the PARSEC v1.2 tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('PARSECv1p2_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'PARSECv1p2_AgeMassGrid_YSO_matrix.mat')
            # Check if the original data file exists, download if necessary
            if not os.path.exists(input_file):
                self.prepare_parsecv1p2_tracks()

            data = scipy.io.loadmat(input_file)

        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    def load_parsecv2p0_tracks(self):
        """
        Load PARSEC v2.0 isochrone tracks and set log_age, masses, and logtlogl.

        Since ysoisochrone v1.2.0 the built-in PARSEC v2.0 grid is built from the PARSEC
        v2.0 *2025* release (non-rotating, solar metallicity Z=0.014). The grid built from
        the older 2022 archive is still available via ``set_tracks('parsec_v2p0_2022')``.

        Output:

        Sets:

        log_age: [array]
            Log age values from the PARSEC v2.0 tracks.
        masses: [array]
            Mass values from the PARSEC v2.0 tracks.
        logtlogl: [array]
            Log T and Log L values from the PARSEC v2.0 tracks.
        """

        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('PARSECv2p0_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'PARSECv2p0_AgeMassGrid_YSO_matrix.mat')
            # Check if the original data file exists, download if necessary
            if not os.path.exists(input_file):
                self.prepare_parsecv2p0_tracks()

            data = scipy.io.loadmat(input_file)

        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']

        # One-time notice (per Python session) that the default is now the 2025 release.
        if not Isochrone._parsec_v2p0_release_notice_shown:
            print("Using the PARSEC v2.0 2025 release (Nguyen et al. 2025). "
                  "For the earlier 2022 grid, use set_tracks('parsec_v2p0_2022').")
            Isochrone._parsec_v2p0_release_notice_shown = True

        return 1

    def load_parsecv2p0_2022_tracks(self):
        """
        Load the *frozen* PARSEC v2.0 grid built from the 2022 archive.

        The 2022 PARSEC v2.0 track archive is no longer distributed by the PARSEC team, so
        this grid is built-in only (it cannot be regenerated from a user directory). It is
        kept for reproducibility of results obtained with ysoisochrone < 1.2.0. For new
        work, use ``set_tracks('parsec')`` (the 2025 release).

        Sets:

        log_age, masses, logtlogl: [array]
            Grid values from the frozen PARSEC v2.0 (2022) build.
        """

        # Built-in only: the upstream 2022 archive was discontinued by the PARSEC team.
        if not self.use_builtin:
            raise ValueError(
                "\nERROR: the PARSEC v2.0 2022 track archive has been discontinued by the "
                "PARSEC team and can no longer be downloaded, so it cannot be built from a "
                "user directory.\n"
                "  -> Use the current default instead:  iso = Isochrone(); iso.set_tracks('parsec')\n"
                "  -> Or supply your own matrix:         iso.set_tracks('customize', load_file=<abs path>)\n"
            )

        print("-----------------------")
        print("NOTE: 'parsec_v2p0_2022' loads a frozen copy of the PARSEC v2.0 grid built "
              "from the 2022 archive.")
        print("It is kept for reproducing results from ysoisochrone < 1.2.0; the current "
              "default ('parsec', the")
        print("2025 release) is used otherwise. For questions about the tracks themselves, "
              "please contact the")
        print("PARSEC team (https://stev.oapd.inaf.it/PARSEC/), not the ysoisochrone "
              "maintainers.")
        print("-----------------------")

        data = utils.load_builtin_matrix('PARSECv2p0_2022_AgeMassGrid_YSO_builtin_matrix.mat')

        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']

        return 1

    def load_mistv1p2_tracks(self):
        """
        Load MIST v1.2 isochrone tracks from .sav file and set log_age, masses, and logtlogl.

        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the MIST v1.2 tracks.
        masses: [array]
            Mass values from the MIST v1.2 tracks.
        logtlogl: [array]
            Log T and Log L values from the MIST v1.2 tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('MIST_v1p2_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'MIST_v1p2_AgeMassGrid_YSO_matrix.mat')
            # Check if the original data file exists, download if necessary
            if not os.path.exists(input_file):
                self.prepare_mistv1p2_tracks()

            data = scipy.io.loadmat(input_file)

        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_atmo2020_tracks(self):
        """
        Load the ATMO 2020 (Phillips et al. 2020) substellar tracks and set log_age, masses,
        and logtlogl. Uses the packaged built-in matrix by default, unless the user provides
        a custom data_dir (then the tracks are downloaded and gridded on first use).

        The grid covers 0.0005-0.075 Msun and ages from 1 Myr to 1 Gyr. Phillips et al. state
        that their model atmospheres are validated for Teff < 2000 K and were extended to
        about 3000 K to follow the most massive brown dwarfs from very early ages.

        Output:

        Sets:

        log_age: [array]
            Log age values from the ATMO 2020 tracks.
        masses: [array]
            Mass values from the ATMO 2020 tracks.
        logtlogl: [array]
            Log T and Log L values from the ATMO 2020 tracks.
        """

        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('ATMO2020_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory
        else:
            input_file = os.path.join(self.data_dir, 'ATMO2020_AgeMassGrid_YSO_matrix.mat')
            # Check if the gridded file exists, download and build it if necessary
            if not os.path.exists(input_file):
                self.prepare_atmo2020_tracks()

            data = scipy.io.loadmat(input_file)

        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']

        # One-time notice (per Python session) about the validity range of the tracks.
        if not Isochrone._atmo2020_notice_shown:
            print("Using the ATMO 2020 tracks (Phillips et al. 2020): 0.0005-0.075 Msun, "
                  "ages >= 1 Myr; the model atmospheres are validated for Teff < 2000 K.")
            Isochrone._atmo2020_notice_shown = True

        return 1


    def load_siess2000_tracks(self):
        """
        Load Siess2000 isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the Siess2000 tracks.
        masses: [array]
            Mass values from the Siess2000 tracks.
        logtlogl: [array]
            Log T and Log L values from the Siess2000 tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('Siess_combined_final_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: Feiden magnetic tracks cannot be generated from the "
                "raw Feiden database because the original magnetic models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected magnetic tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('Feiden2016_magnetic')\n\n"
                "If you want to use your own customized magnetic grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    
    def load_spots0000_tracks(self):
        """
        Load SPOTS isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the SPOTS tracks.
        masses: [array]
            Mass values from the SPOTS tracks.
        logtlogl: [array]
            Log T and Log L values from the SPOTS tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('SPOTS_Fspot_0000_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: SPOTS 0000 cannot be generated from the "
                "raw SPOTS database because the original SPOTS models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected SPOTS tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('SPOTS_0000')\n\n"
                "If you want to use your own customized SPOTS grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_spots0169_tracks(self):
        """
        Load SPOTS isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the SPOTS tracks.
        masses: [array]
            Mass values from the SPOTS tracks.
        logtlogl: [array]
            Log T and Log L values from the SPOTS tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('SPOTS_Fspot_0169_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: SPOTS 0169 cannot be generated from the "
                "raw SPOTS database because the original SPOTS models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected SPOTS tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('SPOTS_0169')\n\n"
                "If you want to use your own customized SPOTS grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_spots0339_tracks(self):
        """
        Load SPOTS isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the SPOTS tracks.
        masses: [array]
            Mass values from the SPOTS tracks.
        logtlogl: [array]
            Log T and Log L values from the SPOTS tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('SPOTS_Fspot_0339_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: SPOTS 0339 cannot be generated from the "
                "raw SPOTS database because the original SPOTS models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected SPOTS tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('SPOTS_0339')\n\n"
                "If you want to use your own customized SPOTS grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    
    def load_spots0508_tracks(self):
        """
        Load SPOTS isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the SPOTS tracks.
        masses: [array]
            Mass values from the SPOTS tracks.
        logtlogl: [array]
            Log T and Log L values from the SPOTS tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('SPOTS_Fspot_0508_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: SPOTS 0508 cannot be generated from the "
                "raw SPOTS database because the original SPOTS models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected SPOTS tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('SPOTS_0508')\n\n"
                "If you want to use your own customized SPOTS grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    
    def load_spots0847_tracks(self):
        """
        Load SPOTS isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the SPOTS tracks.
        masses: [array]
            Mass values from the SPOTS tracks.
        logtlogl: [array]
            Log T and Log L values from the SPOTS tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('SPOTS_Fspot_0847_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: SPOTS 0847 tracks cannot be generated from the "
                "raw SPOTS database because the original SPOTS models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected SPOTS tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('SPOTS_0847')\n\n"
                "If you want to use your own customized SPOTS grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    
    def load_pisa_tracks(self):
        """
        Load Pisa isochrone tracks from .sav file and set log_age, masses, and logtlogl.
        
        Only the built-in corrected matrix is supported. 
        
        Output:
        
        Sets:
        
        log_age: [array]
            Log age values from the Pisa tracks.
        masses: [array]
            Mass values from the Pisa tracks.
        logtlogl: [array]
            Log T and Log L values from the Pisa tracks.
        """
        
        # Case 1: packaged built-in matrix (default)
        if self.use_builtin:
            data = utils.load_builtin_matrix('Pisa_AgeMassGrid_YSO_builtin_matrix.mat')

        # Case 2: user-provided local directory → NOT allowed for magnetic tracks
        else:
            msg = (
                "\nERROR: Pisa tracks cannot be generated from the "
                "raw Pisa database because the original Pisa models contain "
                "known issues at ages younger than 10 Myr.\n\n"
                "The built-in matrix included in ysoisochrone contains corrections "
                "for these issues.\n\n"
                "To use the corrected Pisa tracks:\n"
                "    -> Initialize Isochrone without specifying data_dir:\n"
                "           iso = Isochrone()\n"
                "    -> And then use:\n"
                "           iso.set_tracks('Pisa')\n\n"
                "If you want to use your own customized Pisa grid, you must\n"
                "manually supply a corrected matrix at and use the function\n"
                "    -> iso = ysoisochrone.isochrone.Isochrone()\n"
                "Then set the absolute path to your matrix file, for example\n"
                "    -> mat_file_dir = 'User/isochrones/AgeMassGrid_YSO_customized_matrix.mat'\n"
                "    -> isochrone.set_tracks('customize', load_file=mat_file_dir)\n"
            )
            raise ValueError(msg)
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1
    
    
    def load_tracks_from_customize_matrix(self, load_file):
        """
        Load the isochromes from any customized matrix
        
        Args:
        
            load_file: [str]
                the .mat file that contains mass grid, log_age grid, and logt_logl grid
        
        Sets:
        
            log_age: [array]
                Log age values from the Feiden tracks.
            masses: [array]
                Mass values from the Feiden tracks.
            logtlogl: [array]
                Log T and Log L values from the Feiden tracks.
        """
        
        input_file = os.path.join(load_file)
        data = scipy.io.loadmat(input_file)
        
        print("using the user-specified isochrone matrix of")
        print("%s"%(load_file))
        print("-----------------------")
        
        self.masses = data['mass'][0]
        self.log_age = data['log_age'][0]
        self.logtlogl = data['logt_logl']
        
        return 1

    def set_tracks_legacy(self, track_type, load_file=''):
        """
        Set the isochrone tracks based on track_type.

        Args:
        
            track_type: [str]
                Type of the tracks to use ('baraffe2015' or 'feiden2016' or 'customize').
            load_file: [str]
                the .mat file that contains mass grid, log_age grid, and logt_logl grid
                Default is '', so if you want to read in the customized datafile, 
                remember to set up this parameter

        Output:
        
            Loads the corresponding track (Baraffe or Feiden) and sets the appropriate attributes.
        """
        if track_type.lower() == 'baraffe2015':
            self.load_baraffe2015_tracks()
        elif track_type.lower() in ['feiden2016', 'feiden2016_nob', 'feiden2016_nonmagnetic']:
            self.load_feiden2016_tracks()
        elif track_type.lower() in ['feiden2016_b', 'feiden2016_magnetic']:
            self.load_feiden2016_magnetic_tracks()
        elif track_type.lower() in ['parsec', 'parsec_v2p0']:
            self.load_parsecv2p0_tracks()
        elif track_type.lower() in ['parsec_v2p0_2022', 'parsec2022', 'parsec_2022']:
            self.load_parsecv2p0_2022_tracks()
        elif track_type.lower() == 'parsec_v1p2':
            self.load_parsecv1p2_tracks()
        elif track_type.lower() in ['mist', 'mist_v1p2']:
            self.load_mistv1p2_tracks()
        elif track_type.lower() in ['siess2000']:
            self.load_siess2000_tracks()
        elif track_type.lower() in ['spots0000']:
            self.load_spots0000_tracks()
        elif track_type.lower() in ['spots0169']:
            self.load_spots0169_tracks()
        elif track_type.lower() in ['spots0339']:
            self.load_spots0339_tracks()
        elif track_type.lower() in ['spots0508']:
            self.load_spots0508_tracks()
        elif track_type.lower() in ['spots0847']:
            self.load_spots0847_tracks()
        elif track_type.lower() in ['pisa']:
            self.load_pisa_tracks()
        elif track_type.lower() in ['atmo2020', 'atmo_2020', 'atmo', 'phillips2020']:
            self.load_atmo2020_tracks()
        elif track_type.lower() == 'customize':
            self.load_tracks_from_customize_matrix(load_file)
        else:
            # raise ValueError("Invalid track type. Please choose from available tracks: 'Baraffe2015', 'Feiden2016', 'Feiden2016_magnetic', 'parsec_v1p2', 'parsec_v2p0', 'mist_v1p2', 'siess2000', 'spots0169', 'spots0339', 'spots0508', 'spots0847'.")
            
            try: 
                model = str(track_type)
                
            except ValueError as e:
                
                # raise ValueError(f"Invalid model: {model}. Please choose from 'Baraffe2015', 'Feiden2016', 'Feiden2016_magnetic', 'PARSEC_v2p0' (same as 'PARSEC'), 'PARSEC_v1p2',  'MIST_v1p2' (same as 'MIST'), 'siess2000', 'spots0169', 'spots0339', 'spots0508', 'spots0847', 'pisa', or 'customize'. If you want to use the model = 'customize', you need to provide the absolute directory for the isochrone matrix file isochrone_mat_file. See user manual for how to set up your own isochrone matrix.")
                
                raise ValueError(registry.invalid_track_message(model)) from e
        
        return 1
    
    def load_baraffe2015_atmo2020_tracks(self):
        """
        Load the Baraffe et al. (2015) grid extended below 0.01 Msun with ATMO 2020 (Phillips et al.
        2020), where BHAC15 has no tracks, and set log_age, masses, and logtlogl.

        This is the grid that model='Baraffe_n_ATMO2020' uses for targets with Teff >= 2000 K
        (targets below 2000 K use the ATMO 2020 grid alone). Down to 0.01 Msun it is exactly the
        BHAC15 grid. Below, its mass axis continues with the same 0.01 dex step down to 0.0005 Msun,
        filled from the ATMO 2020 grid (interpolated linearly in log age and log mass; ATMO 2020
        starts at 1 Myr). Both grids come from the built-in matrices, or from data_dir if given.
        The combined grid is built once per data_dir and Python session.

        Output:

        Sets:

        log_age: [array]
            Log age values (the BHAC15 age axis).
        masses: [array]
            Mass values, 0.0005-1.4 Msun.
        logtlogl: [array]
            Log T and Log L values.
        """
        key = ('baraffe2015_atmo2020', self.data_dir)
        if key not in Isochrone._combined_grid_cache:
            bhac = Isochrone(self.data_dir)
            bhac.set_tracks('baraffe2015')
            atmo = Isochrone(self.data_dir)
            atmo.set_tracks('atmo2020')
            Isochrone._combined_grid_cache[key] = utils.extend_grid_to_lower_masses(
                bhac.masses, bhac.log_age, bhac.logtlogl, atmo.masses, atmo.log_age, atmo.logtlogl)

        masses, log_age, logtlogl = Isochrone._combined_grid_cache[key]
        self.masses = masses.copy()
        self.log_age = log_age.copy()
        self.logtlogl = logtlogl.copy()

        return 1

    def set_tracks(self, track_type, load_file='', verbose=False):
        """
        Set the isochrone tracks based on track_type.

        Args:
        
            track_type: [str]
                Type of the tracks to use ('baraffe2015' or 'feiden2016' or 'customize').
            load_file: [str]
                the .mat file that contains mass grid, log_age grid, and logt_logl grid
                Default is '', so if you want to read in the customized datafile, 
                remember to set up this parameter
            verbose: [bool]
                If True, print additional information during track loading. Default is False.

        Output:
        
            Loads the corresponding track (Baraffe or Feiden) and sets the appropriate attributes.
        """
        canonical = registry.normalize_track_name(track_type)

        # Map canonical names -> loader methods
        loaders = {
            "baraffe2015": self.load_baraffe2015_tracks,
            "feiden2016": self.load_feiden2016_tracks,
            "feiden2016_magnetic": self.load_feiden2016_magnetic_tracks,
            "parsec_v2p0": self.load_parsecv2p0_tracks,
            "parsec_v2p0_2022": self.load_parsecv2p0_2022_tracks,
            "parsec_v1p2": self.load_parsecv1p2_tracks,
            "mist_v1p2": self.load_mistv1p2_tracks,
            "siess2000": self.load_siess2000_tracks,
            "spots0000": self.load_spots0000_tracks,
            "spots0169": self.load_spots0169_tracks,
            "spots0339": self.load_spots0339_tracks,
            "spots0508": self.load_spots0508_tracks,
            "spots0847": self.load_spots0847_tracks,
            "pisa": self.load_pisa_tracks,
            "atmo2020": self.load_atmo2020_tracks,
            "baraffe2015_atmo2020": self.load_baraffe2015_atmo2020_tracks,
            # customize handled below
        }

        if canonical == "customize":
            if not load_file:
                # standardized message + extra hint
                raise ValueError(
                    registry.invalid_track_message(track_type)
                    + " (You did not pass load_file=...)"
                )
            self.load_tracks_from_customize_matrix(load_file)
            self.track_type = "customize"
            if verbose:
                print("Using the user-specified isochrone matrix of")
                print(f"{load_file}")
                print(self.grid_source_phrase())
            return 1

        # dispatch
        try:
            loaders[canonical]()
            self.track_type = canonical
            if verbose:
                print(f"Isochrone tracks set to '{canonical}'.")
                print(self.grid_source_phrase())
        except KeyError:
            # Should never happen if registry + loaders stay consistent,
            # but gives a clean error if you forget to add a loader.
            raise RuntimeError(
                f"Track '{canonical}' is registered but has no loader in Isochrone.set_tracks(). "
                "Add it to the loaders dict."
            )

        return 1

    def get_tracks(self):
        """
        Get the current isochrone tracks (log_age, masses, logtlogl).

        Output:
        
        Returns:
        
        log_age: [array]
            Array of log(age) values.
        masses: [array]
            Array of mass values.
        logtlogl: [array]
            Array of log(T) and log(L) values.
        """
        return self.log_age, self.masses, self.logtlogl
