"""
Module Documentation here

Legacy version of the database caller that worked with the SQL version of the database.
Now redundant. See NefDatabaseCaller for the current working caller.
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
_dateModified_ = "$dateModified: 2023-11-24 11:41:44 +0000 (Fri, November, 24, 2023) $"
_version_ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created:
#=========================================================================================
_author_ = "$Author: Morgan Hayward $"
_date_ = "$Date: 2023-11-15 10:46:00 +0000 (Wed, November, 15, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import sqlite3
from sqlite3 import Error
import pandas as pd
from pathlib import Path
import os
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath


class DatabaseCaller:
    def __init__(self, databaseExtention='lib/testing/Database/metabolites.db'):
        databaseExtensionPath = aPath(databaseExtention)
        databasePath = joinPath(metPath, databaseExtensionPath)
        print(databasePath)
        self.database = databasePath
        self.conn = self.create_connection(databasePath)

    def create_connection(self, db_file):
        """One-off method that establishes a connection to the local database for all use in the class"""
        conn = None
        try:
            conn = sqlite3.connect(db_file)
        except Error as e:
            print(e)
        return conn

    def getSimulationData(self, spectrumId):
        spectrumData = self.getSpectrumData(spectrumId)
        peakData = self.getPeakData(spectrumId)
        peakOnlyData = self.getPeakOnlyData(spectrumId)
        couplingData, multipletData = self.getCouplingData(spectrumId)
        simulationData = {'SpectrumData' : spectrumData,
                          'PeakData'     : peakData,
                          'PeakOnlyData' : peakOnlyData,
                          'CouplingData' : couplingData,
                          'MultipletData': multipletData}
        return simulationData

    def get_metabolite_data(self, metabolite_id=None, name=None, field=None):
        """Retrieves the base metadata for the metabolite/s of interest"""
        query = "SELECT * FROM metabolites NATURAL JOIN samples"
        if metabolite_id is not None:
            query = f'{query} WHERE metabolite_id IS "{metabolite_id}"'
        elif name is not None:
            query = f'{query} WHERE name IS "{name}"'
        elif field is not None:
            query = f'{query} WHERE frequency BETWEEN "{field - 1}" AND "{field + 1}"'
        elif name is not None and field is not None:
            query = f'{query} WHERE name IS "{name}" AND frequency BETWEEN "{field - 1}" AND "{field + 1}"'
        metabolite_data = self.execute_query(query)
        return metabolite_data

    def getSampleData(self, sample_id):
        """Retrieves only the relevant sample and spectra data for a particular metabolite entry id"""
        query = f"SELECT * FROM samples WHERE sample_id='{sample_id}'"
        sampleData = self.execute_query(query)
        return sampleData

    def getSpectrumData(self, spectrumId):
        query = f'SELECT * FROM metabolites NATURAL JOIN samples NATURAL JOIN spectra where spectrum_id is "{spectrumId}"'
        spectral_data = self.execute_query(query)
        return spectral_data

    def getPeakData(self, spectrumId):
        """Retrieves all the relevant spectral data for a particular spectrum entry id"""
        query = f"SELECT * FROM spectra NATURAL JOIN multiplets NATURAL JOIN peaks WHERE spectrum_id='{spectrumId}'"
        spectral_data = self.execute_query(query)
        return spectral_data

    def getPeakOnlyData(self, spectrumId):
        """Retrieves the relevant data for a particular spectrum entry id without multiplet data"""
        query = f"SELECT * FROM spectra NATURAL JOIN peaks WHERE spectrum_id='{spectrumId}'"
        spectral_data = self.execute_query(query)
        return spectral_data

    def getSynonymData(self, metabolite_id):
        """Retrieves all synonyms from a given metabolite entry id"""
        query = f"SELECT * FROM synonyms WHERE metabolite_id='{metabolite_id}'"
        synonym_data = self.execute_query(query)
        return synonym_data

    def getCouplingData(self, spectrumId):
        """Retrieves all splitting data from a given spectrum entry id"""
        query = f"SELECT * FROM coupling WHERE spectrum_id='{spectrumId}'"
        couplingData = self.execute_query(query)
        query = f"SELECT * FROM multiplets WHERE spectrum_id='{spectrumId}'"
        multipletData = self.execute_query(query)
        return couplingData, multipletData

    def getSpectra(self, metaboliteId):
        """Retrieves all spectra in the database for the metabolite of in interest"""
        query = f'select * from samples natural join spectra where metabolite_id is "{metaboliteId}"'
        spectraData = self.execute_query(query)
        return spectraData

    def find_ref_by_ppm(self, integral):
        """Takes an integral object from Analysis and queries the database for potential metabolites in the given
        area"""
        lower_limit = integral.limits[0][0]
        upper_limit = integral.limits[0][1]
        query = f'SELECT DISTINCT metabolite_id, name FROM metabolites NATURAL JOIN samples NATURAL JOIN spectra ' \
                f'NATURAL JOIN peaks WHERE shift between "{lower_limit}" and "{upper_limit}"'
        metabolite_data = self.execute_query(query)
        return metabolite_data

    def edit_database(self, table, target_col, new_data, ref_col, ref_data):
        """Edits a single value in a single table in the database"""
        query = f'UPDATE {table} set {target_col} = "{new_data}" where {ref_col} = "{ref_data}"'
        cur = self.conn.cursor()
        cur.execute(query)
        self.conn.commit()

    def delete_row(self, table, target_col, target_val):
        query = f'DELETE FROM {table} WHERE {target_col} = "{target_val}"'
        cur = self.conn.cursor()
        cur.execute(query)
        self.conn.commit()

    # todo refactor to a better name as not all queries read from the database now
    def execute_query(self, query):
        """Returns a dataframe of the results of a select query"""
        data = pd.read_sql(query, self.conn)
        return data

    def executeDeleteQuery(self, query):
        cur = self.conn.cursor()
        cur.execute(query)
        self.conn.commit()

    def add_to_database(self, sample):
        """Automatically handles an Analysis Sample object to add a new entry into the database"""
        tables = {'metabolites': {'metabolite_id'   : [],
                                  'accession'       : [],
                                  'name'            : [],
                                  'description'     : [],
                                  'chemical_formula': [],
                                  'molecular_weight': [],
                                  'smiles'          : [],
                                  'inChi'           : []},
                  'samples'    : {'sample_id'    : [],
                                  'metabolite_id': [],
                                  'pH'           : [],
                                  'amount'       : [],
                                  'reference'    : []},
                  'spectra'    : {'spectrum_id': [],
                                  'sample_id'  : [],
                                  'frequency'  : [],
                                  'temperature': []},
                  'multiplets' : {'multiplet_id': [],
                                  'spectrum_id' : [],
                                  'center'      : [],
                                  'atom_ref'    : [],
                                  'multiplicity': []},
                  'couplings'  : {'coupling_id'  : [],
                                  'multiplet_id1': [],
                                  'multiplet_id2': [],
                                  'j_constant'   : [],
                                  'spectrum_id'  : []},
                  'peaks'      : {'peak_id'     : [],
                                  'spectrum_id' : [],
                                  'multiplet_id': [],
                                  'shift'       : [],
                                  'intensity'   : [],
                                  'width'       : []},
                  'synonyms'   : {'metabolite_id': [],
                                  'synonym'      : []},
                  'isin'       : {'metabolite_id': [],
                                  'group'        : []},
                  'ontology'   : {'group'     : [],
                                  'definition': []}}
        tables['samples']['sample_id'].append(sample.pid)
        tables['samples']['pH'].append(sample.pH)
        tables['samples']['amount'].append(None)
        tables['samples']['reference'].append(None)

        for component in sample.sampleComponents:
            substance = component.substance
            if substance.substanceType == 'Molecule':
                tables['metabolites']['metabolite_id'].append(substance.pid.rstrip('.'))
                tables['metabolites']['accession'].append(None)
                tables['metabolites']['name'].append(substance.name)
                tables['metabolites']['description'].append(substance.comment)
                tables['metabolites']['chemical_formula'].append(substance.empiricalFormula)
                tables['metabolites']['molecular_weight'].append(substance.molecularMass)
                tables['metabolites']['smiles'].append(substance.smiles)
                tables['metabolites']['inChi'].append(substance.inChi)
                tables['samples']['metabolite_id'].append(substance.pid.rstrip('.'))
                for spectrum in substance.referenceSpectra:
                    tables['spectra']['sample_id'].append(sample.pid)
                    tables['spectra']['spectrum_id'].append(spectrum.pid)
                    tables['spectra']['frequency'].append(spectrum.spectrometerFrequencies[0])
                    tables['spectra']['temperature'].append(spectrum.temperature)
                    for multiplet in spectrum.multiplets:
                        tables['multiplets']['spectrum_id'].append(spectrum.pid)
                        tables['multiplets']['multiplet_id'].append(multiplet.pid)
                        tables['multiplets']['center'].append(multiplet.position[0])
                        tables['multiplets']['atom_ref'].append(multiplet.comment.split(',')[1])
                        tables['multiplets']['multiplicity'].append(multiplet.comment.split(',')[0])
                        for peak in multiplet.peaks:
                            tables['peaks']['multiplet_id'].append(multiplet.pid)
                            tables['peaks']['spectrum_id'].append(spectrum.pid)
                            tables['peaks']['peak_id'].append(peak.pid)
                            tables['peaks']['intensity'].append(str(peak.height))
                            tables['peaks']['shift'].append(str(peak.position[0]))
                            tables['peaks']['width'].append(peak.lineWidths[0])

        metabolites = pd.DataFrame(tables['metabolites'])
        metabolites.to_sql('metabolites', self.conn, if_exists='append', index=False)
        samples = pd.DataFrame(tables['samples'])
        samples.to_sql('samples', self.conn, if_exists='append', index=False)
        spectra = pd.DataFrame(tables['spectra'])
        spectra.to_sql('spectra', self.conn, if_exists='append', index=False)
        peaks = pd.DataFrame(tables['peaks'])
        peaks.to_sql('peaks', self.conn, if_exists='append', index=False)
        peaks = pd.DataFrame(tables['multiplets'])
        peaks.to_sql('multiplets', self.conn, if_exists='append', index=False)

    def removeSpectrumFromDatabase(self, spectrum_id):
        for tableName in ['spectra', 'peaks', 'coupling', 'multiplets']:
            query = f"DELETE FROM {tableName} WHERE spectrum_id IS {spectrum_id}"
            self.executeDeleteQuery(query)

    def removeSampleFromDatabase(self, sample_id):
        query = f"DELETE FROM samples WHERE spectrum_id IS {sample_id}"
        self.executeDeleteQuery(query)
        query = f"SELECT spectrum_id FROM spectra WHERE sample_id is {sample_id}"
        spectrumIdsTable = self.execute_query(query)
        for spectrumId in spectrumIdsTable['spectrum_id']:
            self.removeSpectrumFromDatabase(spectrumId)

    def removeSubstanceFromDatabase(self, metabolite_id):
        query = f"SELECT sample_id FROM samples WHERE metabolite_id is {metabolite_id}"
        sampleIdsTable = self.execute_query(query)
        for tableName in ['metabolites', 'samples', 'synonyms', 'concentrations', 'isin']:
            query = f"DELETE FROM {tableName} WHERE metabolite_id IS {metabolite_id}"
            self.executeDeleteQuery(query)
        for sampleId in sampleIdsTable['sample_id']:
            self.removeSampleFromDatabase(sampleId)
