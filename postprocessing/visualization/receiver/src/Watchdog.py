#!/usr/bin/env python3
# SPDX-License-Identifier: BSD-3-Clause
##
# @file
# This file is part of SeisSol.
#
# @author Sebastian Rettenberger (sebastian.rettenberger AT tum.de, http://www5.in.tum.de/wiki/index.php/Sebastian_Rettenberger)
#
# @section LICENSE
# Copyright (c) 2016, SeisSol Group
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

"""Keeps the plots of a running simulation up to date."""

from PyQt5.QtCore import QThread, pyqtSignal

class Watchdog(QThread):
	"""A thread that lets the viewer read its folders again every three seconds."""

	fileChanged = pyqtSignal(name='fileChanged')

	def __init__(self, parent = None):
		QThread.__init__(self, parent)

		self.__enabled = False
		self.__folders = []

	def __del__(self):
		self.__enabled = False
		self.wait()

	def toggle(self):
		"""Switches the thread on or off."""
		self.__enabled = not self.__enabled
		if self.__enabled:
			self.start()

	def addFolder(self, folder):
		"""Adds a folder to those that are watched."""
		if folder:
			self.__folders.append(folder)

	def removeFolder(self, folder):
		"""Removes a folder from those that are watched."""
		try:
			self.__folders.remove(folder)
		except ValueError:
			# Can happen if folder was empty
			pass

	def run(self):
		"""The loop of the thread."""
		while self.__enabled:
			# TODO check files
			self.fileChanged.emit()
			self.sleep(3)
