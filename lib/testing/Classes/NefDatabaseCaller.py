import sqlite3
from sqlite3 import Error
import pandas as pd
from pathlib import Path
import json
import os
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, exportNef


class NefDatabaseCaller:
    """
    Class for managing the movement of data into and out of the database.
    This class operates on the database in NEF format.
    For the legacy class for SQL database reading, see DatabaseCallerSql.py
    """
    def __init__(self, project, directoryPath):
        if not isinstance(directoryPath, str):
            raise ValueError(f'Database directory path is an improper type. Need: str. Got: {type(directoryPath)}')
        self.directoryPath = Path(directoryPath)
        self.nefReader = CcpnNefReader(project.application)
        self.nefReader.project = project
        with open(self.directoryPath.joinpath('metabolites.json')) as file:
            self.metaData = json.load(file)

    ############################
    # Loading from NEF methods #
    ############################

    def getDatabaseMetaData(self):
        with open(self.directoryPath.joinpath('metabolites.json')) as file:
            metadata = json.load(file)
        return pd.DataFrame(metadata)

    def refreshDatabaseMetaDataFile(self):
        files = os.listdir(self.directoryPath)
        if 'metabolites.json' in files:
            files.remove('metabolites.json')
        jsonDict = {}
        for file in files:
            fileData = self.nefReader.getNefData(path=self.directoryPath.joinpath(file))
            ssf = fileData[f'ccpn_substance_{file.removesuffix(".nef")}.metabolite']
            jsonDict[ssf['name']] = {'smiles': ssf['smiles'],
                                     'empirical_formula': ssf['empirical_formula'],
                                     'molecular_mass': ssf['molecular_mass'],
                                     'description': ssf['comment']}
        # Serializing json
        json_object = json.dumps(jsonDict, indent=4)
        # Writing to sample.json
        with open(self.directoryPath.joinpath('metabolites.json'), "w") as outfile:
            outfile.write(json_object)

    def getFileData(self, fileName):
        # If loading from a nef file
        filePath = self.directoryPath.joinpath(fileName)
        fileData = self.nefReader.getNefData(path=filePath)
        return fileData

    def getMetaboliteData(self, name):
        pass

    def getSampleData(self, fileData, sampleId):
        """Retrieves only the relevant sample and spectra data for a particular metabolite entry id"""
        sample = self.nefReader.load_ccpn_sample(self.project, fileData[[key for key in fileData.keys() if key.startswith('ccpn_sample')][0]])
        return sample

    def getSpectrumData(self):
        pass

    def getMultipletData(self):
        pass

    def getPeakData(self):
        pass

    def getCouplingData(self):
        pass

    def getSimulationData(self, spectrumId):
        spectrumData = self.getSpectrumData(spectrumId)
        peakData = self.getPeakData(spectrumId)
        peakOnlyData = self.getPeakOnlyData(spectrumId)
        couplingData, multipletData = self.getCouplingData(spectrumId)
        simulationData = {'SpectrumData': spectrumData,
                          'PeakData': peakData,
                          'PeakOnlyData': peakOnlyData,
                          'CouplingData': couplingData,
                          'MultipletData': multipletData}
        return simulationData

    def add_to_database(self, sample):
        pass
