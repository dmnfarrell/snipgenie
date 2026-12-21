#!/usr/bin/env python

"""
    snipgenie methods for cmd line tool.
    Created Nov 2019
    Copyright (C) Damien Farrell

    This program is free software; you can redistribute it and/or
    modify it under the terms of the GNU General Public License
    as published by the Free Software Foundation; either version 3
    of the License, or (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warroanty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software
    Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
"""

import sys,os,subprocess,glob,re
import time, datetime
import platform, resource

if 'Windows' in platform.platform():
    defaultfont = 'Arial'
else:
    defaultfont = 'Lato'
defaults = {
            'FONT' :defaultfont,
            'FONTSIZE' : 10,
            'TIMEFORMAT' :'%m/%d/%Y',
            'PLOTSTYLE' : 'bmh',
            'ICONSIZE' : 20,
            'DPI' : 100,
         }
#populate current class variable
for k in defaults:
    vars()[k] = defaults[k]

def set_nofile_soft(target_soft: int) -> tuple[int, int]:
    """Set nofile limit on linux for bcftools."""

    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if hard == resource.RLIM_INFINITY:
        new_soft = target_soft
    else:
        new_soft = min(target_soft, hard)

    if new_soft > soft:
        resource.setrlimit(resource.RLIMIT_NOFILE, (new_soft, hard))

    return resource.getrlimit(resource.RLIMIT_NOFILE)

current_soft, current_hard = set_nofile_soft(65536)
#print(f"Python RLIMIT_NOFILE: soft={current_soft}, hard={current_hard}")
