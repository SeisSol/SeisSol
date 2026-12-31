# SPDX-License-Identifier: BSD-3-Clause
##
# @file
# This file is part of SeisSol.
#
# @author Carsten Uphoff (c.uphoff AT tum.de, http://www5.in.tum.de/wiki/index.php/Carsten_Uphoff,_M.Sc.)
# @author Sebastian Rettenberger (sebastian.rettenberger AT tum.de, http://www5.in.tum.de/wiki/index.php/Sebastian_Rettenberger)
#
# @section LICENSE
# Copyright (c) 2015-2016, SeisSol Group
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from this
#    software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
#
# @section DESCRIPTION
#

"""The list of receivers of the viewer."""

from PyQt5.QtCore import *
from PyQt5.QtGui import *
from PyQt5.QtWidgets import *

import os
import copy

import Hdf5
import Tecplot
import Waveform

class Navigation(QWidget):
  """Lists the receivers of a folder and tells which of them are selected."""

  activeItemChanged = pyqtSignal(name='activeItemChanged')
  folderChanged = pyqtSignal(str, str, name='folderChanged')
  close = pyqtSignal(QWidget, name='close')

  def __init__(self, noclose = False, parent = None):
    super(Navigation, self).__init__(parent)

    self.currentFolder = ''

    openIcon = QIcon.fromTheme('folder-open')
    openButton = QPushButton(openIcon, '', self)
    openButton.clicked.connect(self.selectFolder)
    refreshIcon = QIcon.fromTheme('view-refresh')
    refreshButton = QPushButton(refreshIcon, '', self)
    refreshButton.clicked.connect(self.refreshFolder)
    if not noclose:
      closeIcon = QIcon.fromTheme('window-close')
      closeButton = QPushButton(closeIcon, '', self)
      closeButton.clicked.connect(self.emitClose)

    self.receiverList = QListView(self)
    self.model = QStandardItemModel()
    self.receiverList.setModel(self.model)
    self.receiverList.clicked.connect(self.activeItemChanged)

    buttonLayout = QHBoxLayout()
    buttonLayout.addWidget(openButton)
    buttonLayout.addWidget(refreshButton)
    if not noclose:
      buttonLayout.addWidget(closeButton)
    buttonLayout.addStretch()

    layout = QVBoxLayout(self)
    layout.addLayout(buttonLayout)
    self.receiverList.setMaximumWidth(120)
    layout.addWidget(self.receiverList)

  def selectFolder(self):
    """Asks the user for a folder and reads it."""
    folder = QFileDialog.getExistingDirectory(self, 'Open directory', self.currentFolder, QFileDialog.ShowDirsOnly)
    if not folder=='':
      folder = str(folder)
      self.readFolder(folder)
      self.folderChanged.emit(self.currentFolder, folder)
      self.currentFolder = folder

  def readFolder(self, folder):
    """Lists the receivers of a folder. The selected row stays the same."""
    if len(folder) != 0:
      currentIndex = self.receiverList.currentIndex()
      self.model.clear()

      files = [f for f in os.listdir(folder) if os.path.isfile(os.path.join(folder,f))]
      files.sort()
      # an item is a receiver, holding a waveform per simulation; an HDF5 file holds all of them
      receivers = []
      for f in files:
        if f.endswith('dat'):
          waveforms = Tecplot.read(os.path.join(folder,f))
          if waveforms:
            receivers.append((f, waveforms))
        elif Hdf5.isReceiverFile(f):
          receivers += Hdf5.read(os.path.join(folder,f))
      numValidFiles = 0
      for label, waveforms in receivers:
        item = QStandardItem(label)
        item.setData(waveforms)
        self.model.appendRow(item)
        numValidFiles = numValidFiles + 1

      if currentIndex.row() >= 0 and numValidFiles > currentIndex.row():
        newIndex = self.model.index(currentIndex.row(), currentIndex.column())
        self.receiverList.setCurrentIndex(newIndex)
        self.activeItemChanged.emit()

  def getActiveWaveforms(self):
    """Copies of the waveforms of the selected receivers, for the filters to change."""
    waveforms = []
    for index in self.receiverList.selectedIndexes():
      for wf in self.model.itemFromIndex(index).data():
        waveforms.append( copy.deepcopy(wf) )
    return waveforms

  def refreshFolder(self):
    """Reads the folder again."""
    self.readFolder(self.currentFolder)
    if not self.receiverList.selectionModel().hasSelection():
      self.activeItemChanged.emit()

  def numberOfRows(self):
    """The number of receivers in the list."""
    return self.model.rowCount()

  def selectWaveformAt(self, row):
    """Selects the receiver in the given row, and only this one."""
    self.receiverList.selectionModel().select(self.model.index(row, 0), QItemSelectionModel.ClearAndSelect)

  def emitClose(self):
    """Tells the viewer that this list is to go."""
    self.folderChanged.emit(self.currentFolder, '')
    self.close.emit(self)
