"""
Module Documentation here

Class for managing the movement of data into and out of the database.
This class operates on the database in NEF format.
For the legacy class for SQL database reading, see DatabaseCallerSql.py

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
_copyright_ = ""
_credits_ = ""
_licence_ = ("")
_reference_ = ("")
#=========================================================================================
# Last code modification:
#=========================================================================================
_modifiedBy_ = "$modifiedBy: Morgan Hayward $"
_dateModified_ = "$dateModified: 2023-11-24 11:01:07 +0000 (Fri, November, 24, 2023) $"
_version_ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created:
#=========================================================================================
_author_ = "$Author: Morgan Hayward $"
_date_ = "$Date: 2023-11-15 10:46:00 +0000 (Wed, November, 15, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import numpy as np
import pandas as pd
from pathlib import Path
import json
import os
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, exportNef
from ccpn.util.Logging import getLogger
from ccpn.core.lib.ContextManagers import progressHandler


class NefDatabaseCaller:
    def __init__(self, project, directoryPaths):
        for directoryPath in directoryPaths:
            if not isinstance(directoryPath, str):
                raise ValueError(f'Database directory path is an improper type. Need: str. Got: {type(directoryPath)}')
        self.nefReader = CcpnNefReader(project.application)
        self.nefReader.project = project
        self._setUpData(directoryPaths)

    def _setUpData(self, directoryPaths):
        self.directoryPaths = [Path(directoryPath) for directoryPath in directoryPaths]
        self.metaDataDict = {}
        self.peaksDataDict = {}
        for directoryPath in self.directoryPaths:
            if not aPath(directoryPath).exists():
                getLogger().warning(f'Unable to find {directoryPath} as database path.')
                continue
            if not any([file.endswith('.nef') for file in os.listdir(directoryPath)]):
                getLogger().warning(f'No NEF files were found in {directoryPath}.')
                continue
                # raise Exception(f'No NEF files were found in {directoryPath}.')
            if 'metabolites.json' not in os.listdir(directoryPath):
                getLogger().info(f'No metabolites.json file found in {directoryPath}. Creating a metabolites.json file...')
                self.refreshDatabaseMetabolitesData(directoryPath)
            with open(directoryPath.joinpath('metabolites.json')) as file:
                metaData = json.load(file)
                for key in metaData.keys():
                    metaData[key]['directory_path'] = str(directoryPath)
                self.metaDataDict = self.metaDataDict | metaData
            if 'peaks.json' not in os.listdir(directoryPath):
                getLogger().info(f'No peaks.json file found in {directoryPath}. Creating a peaks.json file...')
                self.refreshDatabasePeakData(directoryPath)
            if any([os.stat(directoryPath.joinpath(filepath)).st_mtime > os.stat(directoryPath.joinpath('metabolites.json')).st_mtime for filepath in os.listdir(directoryPath) if filepath not in ['metabolites.json', 'peaks.json']]):
                getLogger().info(f'New files detected in database {directoryPath}. Refreshing metadata files...')
                self.refreshDatabaseMetabolitesData(directoryPath)
                self.refreshDatabasePeakData(directoryPath)
            with open(directoryPath.joinpath('peaks.json')) as file:
                peaksData = json.load(file)
                self.peaksDataDict = self.peaksDataDict | peaksData
        df = pd.DataFrame(self.metaDataDict).transpose().sort_index()
        columns = list(df.columns)
        df['name'] = df.index
        self.metaData = df[['name'] + columns]

    def getDatabaseMetaData(self):
        """Retrieves the metadata from the json file and returns it in a dataframe."""
        for directoryPath in self.directoryPaths:
            with open(directoryPath.joinpath('metabolites.json')) as file:
                metadata = json.load(file)
                self.metaDataExample = metadata
        df = pd.DataFrame(metadata).transpose().sort_index()
        columns = list(df.columns)
        df['name'] = df.index
        return df[['name'] + columns]

    def refreshDatabaseMetabolitesData(self, directoryPath):
        """Regenerates the json metadata file in the database directory. Called if the metadata file isn't found."""
        files = [file for file in os.listdir(directoryPath) if file.endswith('.nef')]
        if 'metabolites.json' in files:
            files.remove('metabolites.json')
        jsonDict = {}
        with progressHandler(title='Loading',
                             maximum=len(files),
                             text='Building metabolites.json metadata file.',
                             hideCancelButton=True) as progress:
            for filenum, file in enumerate(files):
                try:
                    fileData = self.nefReader.getNefData(path=directoryPath.joinpath(file))
                    ssf = fileData[[key for key in fileData if key.startswith('ccpn_substance')][0]]
                    # ssf = fileData[f'ccpn_substance_{file.removesuffix(".nef")}.metabolite'] # Error here if the file is not readable
                    jsonDict[ssf['name']] = {'smiles'           : ssf['smiles'],
                                             'inchi'            : ssf['inchi'],
                                             'empirical_formula': ssf['empirical_formula'],
                                             'molecular_mass'   : ssf['molecular_mass'],
                                             'description'      : ssf['comment'],
                                             'hmdb_accession'   : ssf['hmdb_accession']}
                except Exception as es:
                    getLogger().warning(f'Could not get meta data from {file}: {es}')
                progress.setValue(filenum)
        # Serializing json
        json_object = json.dumps(jsonDict, indent=4)
        # Writing to sample.json
        with open(directoryPath.joinpath('metabolites.json'), "w") as outfile:
            outfile.write(json_object)

    def getDatabasePeakData(self, directoryPath):
        """Retrieves the peak data from the peak file and returns a dataframe"""
        with open(directoryPath.joinpath('peaks.json')) as file:
            peaksData = json.load(file)
        # df = pd.DataFrame(peaksData).transpose().sort_index()
        # columns = list(df.columns)
        # df['name'] = df.index
        # return df[['name'] + columns]
        return peaksData

    def refreshDatabasePeakData(self, directoryPath):
        """Regenerates the peak file in the database directory. Called if the peak file isn't found."""
        files = [file for file in os.listdir(directoryPath) if file.endswith('.nef')]
        if 'peaks.json' in files:
            files.remove('peaks.json')
        jsonDict = {}
        with progressHandler(title='Loading',
                             maximum=len(files),
                             text='Building peaks.json metadata file.',
                             hideCancelButton=True) as progress:
            for filenum, file in enumerate(files):
                try:
                    fileData = self.nefReader.getNefData(path=directoryPath.joinpath(file))
                    # ssf = fileData[f'ccpn_substance_{file.removesuffix(".nef")}.metabolite']
                    ssf = fileData[[key for key in fileData if key.startswith('ccpn_substance')][0]]
                    jsonDict[ssf['name']] = []
                    spectra = self.getSpectraData(fileData)
                    for spectrumId in spectra['simulation_id']:
                        signalData = self.getSignalData(fileData, spectrumId)
                        shifts = signalData['chemical_shift']
                        jsonDict[ssf['name']] = jsonDict[ssf['name']] + list(shifts)
                except Exception as es:
                    getLogger().warning(f'Could not get peak data from {file}: {es}')
                progress.setValue(filenum)
        # Serializing json
        json_object = json.dumps(jsonDict, indent=4)
        # Writing to sample.json
        with open(directoryPath.joinpath('peaks.json'), "w") as outfile:
            outfile.write(json_object)

    def getDatabaseMultipletData(self, directoryPath):
        """Retrieves the multiplet data from the peak file and returns a dataframe"""
        with open(directoryPath.joinpath('multiplets.json')) as file:
            multipletsData = json.load(file)
        # df = pd.DataFrame(peaksData).transpose().sort_index()
        # columns = list(df.columns)
        # df['name'] = df.index
        # return df[['name'] + columns]
        return multipletsData

    def refreshDatabaseMultipletData(self, directoryPath):
        """Regenerates the multiplet file in the database directory. Called if the multiplet file isn't found."""
        files = os.listdir(directoryPath)
        if 'multiplets.json' in files:
            files.remove('multiplets.json')
        jsonDict = {}
        for file in files:
            fileData = self.nefReader.getNefData(path=directoryPath.joinpath(file))
            spectra = self.getSpectraData(fileData)
            for spectrumId in spectra['simulation_id']:
                multipletData = self.getMultipletData(fileData, spectrumId)
                centers = multipletData['center']
                jsonDict[spectrumId] = list(centers)
        # Serializing json
        json_object = json.dumps(jsonDict, indent=4)
        # Writing to sample.json
        with open(directoryPath.joinpath('multiplets.json'), "w") as outfile:
            outfile.write(json_object)

    def getFileData(self, substanceName):
        """Gets the data object from a NEF file."""
        try:
            directoryPath = Path(self.metaDataDict[substanceName]['directory_path'])
            filePath = directoryPath.joinpath(f'{substanceName}.nef')
            fileData = self.nefReader.getNefData(path=filePath)
        except Exception as es:
            getLogger().warning(f'Could not read NEF file for simulation: {es}')
        else:
            return fileData

    def getMetaboliteData(self, fileData):
        """Gets the substance save frame."""
        return [fileData[key] for key in fileData.keys() if key.startswith('ccpn_substance')][0]

    def getSamplesSaveFrames(self, fileData):
        """Retrieves all the sample save frames in the file."""
        return [fileData[key] for key in fileData.keys() if key.startswith('ccpn_sample')]

    def getSampleData(self, fileData, sampleId):
        """Retrieves only the relevant sample and spectra data for a particular metabolite entry id"""
        sample = self.nefReader.load_ccpn_sample(self.project, fileData[[key for key in fileData.keys() if key.startswith('ccpn_sample')][0]])
        return sample

    def getSpectraSaveFrames(self, fileData):
        """Retrieves all the spectra save frames in the file."""
        return [fileData[key] for key in fileData.keys() if key.startswith('nef_nmr_spectrum')]

    def getSpectraData(self, fileData):
        """Creates and returns a data frame of all the spectra in the file."""
        substSf = self.getMetaboliteData(fileData)
        specSfs = self.getSpectraSaveFrames(fileData)
        sampSfs = self.getSamplesSaveFrames(fileData)
        data = pd.DataFrame(data=None, columns=['simulation_type',
                                                'spectrometer_frequency',
                                                'metabolite_concentration',
                                                'concentration_units',
                                                'sample_pH',
                                                'temperature',
                                                'original_database_id',
                                                'ccpn_database_relative_path',
                                                'file_name',
                                                'simulation_id',
                                                'sample_name',
                                                'simulation_origin'])
        for spectrumSf in specSfs:
            ogDbId = None
            if spectrumSf['ccpn_origin'] == 'HMDB':
                ogDbId = substSf['hmdb_accession']
            elif spectrumSf['ccpn_origin'] == 'BMRB':
                ogDbId = substSf['bmrb_accession']
            sampleSf = [sf for sf in sampSfs if sf.name == spectrumSf['ccpn_sample']][0]
            specFrequency = spectrumSf['nef_spectrum_dimension'].data[0]['spectrometer_frequency']
            if specFrequency is not None:
                specFrequency = float(specFrequency)
            metabConc = sampleSf['ccpn_sample_component'].data[0]['concentration']
            if metabConc is not None:
                metabConc = float(metabConc)
            row = {'simulation_type'            : spectrumSf['ccpn_spectrum_type'],
                   'spectrometer_frequency'     : specFrequency,
                   'metabolite_concentration'   : metabConc,
                   'concentration_units'        : sampleSf['ccpn_sample_component'].data[0]['concentration_unit'],
                   'sample_pH'                  : None,
                   'temperature'                : None,
                   'original_database_id'       : ogDbId,
                   'ccpn_database_relative_path': spectrumSf['ccpn_spectrum_file_path'],
                   'file_name'                  : f'{substSf["name"]}.nef',
                   'simulation_id'              : spectrumSf['sf_framecode'],
                   'sample_name'                : sampleSf['name'],
                   'simulation_origin'          : spectrumSf['ccpn_origin']}
            data.loc[len(data)] = row
        return data.astype(object)

    def getSpectrumData(self, fileData, spectrumId):
        """Returns a data frame of the spectrum of interest"""
        specSf = fileData[spectrumId]
        pass

    def getMultipletData(self, fileData, spectrumName):
        """Retrieves the multiplet data and returns it in a data frame."""
        specSf = fileData[spectrumName]
        multipletDf = pd.DataFrame(data=None, columns=['center', 'scale', 'ssm_indices'])
        for multiplet in specSf['ccpn_multiplet'].data:
            row = {'center'     : float(multiplet['position'].split(',')[0].lstrip('(')),
                   'scale'      : 1,
                   'ssm_indices': []}
            multipletDf.loc[multiplet['multiplet_serial']] = row
        return multipletDf

    def getSignalData(self, fileData, spectrumName):
        """
        Retrieves the peak/signal data and returns it in a data frame.
        Normalises peak height relative to the tallest peak.
        """
        specSf = fileData[spectrumName]
        signalData = {'chemical_shift': {}, 'height': {}, 'width': {}, 'multiplet_id': {}}
        for peak in specSf['nef_peak'].data:
            signalData['chemical_shift'][peak['index']] = peak['position_1']
            signalData['height'][peak['index']] = peak['height']
            signalData['width'][peak['index']] = 1.0
            signalData['multiplet_id'][peak['index']] = None
        signalDf = pd.DataFrame(signalData)
        signalDf['height'] = signalDf['height'] / max(signalDf['height'])
        return signalDf

    def getSsmData(self, fileData, spectrumName):
        """Retrieves the ssm data and returns it in an array."""
        specSf = fileData[spectrumName]
        ssm = np.array([list(row.values()) for row in specSf['ccpn_spin_system_matrix'].data])
        return ssm

    def getSimulationData(self, fileData, spectrumName):
        """Gathers the data required to simulate a single spectrum and returns it in the form preferred by the simulated
        spectrum.
        multiplets and signals are pandas dataframes, ssm is a numpy array."""
        signals = None
        ssm = None
        if 'ccpn_spin_system_matrix' not in fileData[spectrumName].keys():
            multiplets = self.getMultipletData(fileData, spectrumName)
            signals = self.getSignalData(fileData, spectrumName)
            for row in fileData[spectrumName]['ccpn_multiplet_peaks'].data:
                signals.loc[row['peak_serial'], 'multiplet_id'] = row['multiplet_serial']
        else:
            ssm = self.getSsmData(fileData, spectrumName)
            multiplets = pd.DataFrame(data=None, columns=['center', 'scale', 'ssm_indices'])
            for i, row in enumerate(ssm):
                if ssm[i][i] in list(multiplets['center']):
                    multiplets.loc[multiplets['center'] == ssm[i][i], 'ssm_indices'].iloc[0].append(i)
                else:
                    multiplets.loc[len(multiplets) + 1] = {'center': ssm[i][i], 'scale': 1.0, 'ssm_indices': [i]}
        return multiplets, signals, ssm

    def add_to_database(self, sample):
        pass
