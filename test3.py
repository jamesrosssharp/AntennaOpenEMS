# -*- coding: utf-8 -*-
"""
 Simple Patch Antenna Tutorial

 Tested with
  - python 3.10
  - openEMS v0.0.34+

 (c) 2015-2023 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

### Import Libraries
import os, tempfile
from pylab import *

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import *

from scipy.signal import find_peaks

from IFA_openems import create_IFA

### General parameter setup

post_proc_only = False

#98.75 mm
#Length: 84.14 mm

#scalars = [0.95, 0.96, 0.97, 0.98, 0.99, 1.0, 1.01] 
scalars = [1.0]

for i in range(len(scalars)): #0.98

    Sim_Path = os.path.join(tempfile.gettempdir(), "patch_{}".format(i))

    print()
    print()
    print("=================================")

    f0 = 1.227e9

    lambda_on_4         = 299792458 / f0 / 4 * 1000 
    stub_length         = 18.7
    arm_thickness       = 2.5
    stub_thickness      = 2.5

    #substrate setup
    substrate_epsR   = 3.3
    substrate_kappa  = 1e-3 * 2*pi*2.45e9 * EPS0*substrate_epsR
    substrate_width  = 200
    substrate_length = 200
    substrate_thickness = 0.2
    substrate_cells = 1

    #setup feeding
    feed_pos = -5 
    feed_R = 331 #28.8     #feed resistance

    # size of the simulation box
    SimBox = np.array([250, 250, 150])

    # setup FDTD parameter & excitation function
    f0 = 2e9 # center frequency
    fc = 1e9 # 20 dB corner frequency

    ### FDTD setup
    ## * Limit the simulation to 30k timesteps
    ## * Define a reduced end criteria of -40dB
    FDTD = openEMS(NrTS=120000, EndCriteria=1e-3)
    FDTD.SetGaussExcite( f0, fc )
    FDTD.SetBoundaryCond( ['MUR', 'MUR', 'MUR', 'MUR', 'MUR', 'MUR'] )


    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh_res = C0/(f0+fc)/1e-3/30

    ### Generate properties, primitives and mesh-grid
    #initialize the mesh with the "air-box" dimensions
    mesh.AddLine('x', [-SimBox[0]/2, SimBox[0]/2])
    mesh.AddLine('y', [-SimBox[1]/2, SimBox[1]/2])
    mesh.AddLine('z', [-SimBox[2]/3, SimBox[2]*2/3])

    # create ifa
    
    port = create_IFA( FDTD,
                CSX,
                lambda_on_4         = lambda_on_4, 
                stub_length         = stub_length,
                arm_thickness       = arm_thickness,
                substrate_thickness = substrate_thickness,
                stub_thickness      = stub_thickness,
                mesh_res            = mesh_res,
                substrate_epsR      = substrate_epsR,
                substrate_kappa     = substrate_kappa,
                substrate_cells     = substrate_cells,
                feed_R              = feed_R,
                mesh                = mesh,
                feed_pos            = feed_pos,
                substrate_width      = substrate_width,
                substrate_length     = substrate_length
                )

    # Add the nf2ff recording box
    nf2ff = FDTD.CreateNF2FFBox()

    dump = CSX.AddDump('Et', dump_type = 0, file_type = 0)
    dump.AddBox([-substrate_width / 2, -substrate_length / 2, 0], [substrate_width / 2, substrate_length / 2, substrate_thickness])

    ### Run the simulation
    if 1:  # debugging only
        CSX_file = os.path.join(Sim_Path, 'simp_patch.xml')
        if not os.path.exists(Sim_Path):
            os.mkdir(Sim_Path)
        CSX.Write2XML(CSX_file)
        from CSXCAD import AppCSXCAD_BIN
        os.system("/home/jrsharp/opt/openEMS/bin/AppCSXCAD" + ' "{}"'.format(CSX_file))
        print("BLah")

    if not post_proc_only:
        FDTD.Run(Sim_Path, cleanup=True)


    ### Post-processing and plotting
    f = np.linspace(max(1e9,f0-fc),f0+fc,401)
    port.CalcPort(Sim_Path, f)
    s11 = port.uf_ref/port.uf_inc
    s11_dB = 20.0*np.log10(np.abs(s11))
    figure()
    plot(f/1e9, s11_dB, 'k-', linewidth=2, label='$S_{11}$')
    grid()
    legend()
    ylabel('S-Parameter (dB)')
    xlabel('Frequency (GHz)')

    #show()

    peaks = find_peaks(-s11_dB, height = 1)
    print("Peaks: ")
    print(peaks)
    for p in peaks[0]:
        print("{:1.3f} GHz".format(f[p] / 1e9))


    if 1:

        idx = np.where((s11_dB<-10) & (s11_dB==np.min(s11_dB)))[0]
        if not len(idx)==1:
            print('No resonance frequency found for far-field calulation')
        else:
            f_res = f[idx[0]]
            theta = np.arange(-180.0, 180.0, 2.0)
            phi   = [0., 90.]
            nf2ff_res = nf2ff.CalcNF2FF(Sim_Path, f_res, theta, phi, center=[0,0,1e-3])

            figure()
            E_norm = 20.0*np.log10(nf2ff_res.E_norm[0]/np.max(nf2ff_res.E_norm[0])) + 10.0*np.log10(nf2ff_res.Dmax[0])
            plot(theta, np.squeeze(E_norm[:,0]), 'k-', linewidth=2, label='xz-plane')
            plot(theta, np.squeeze(E_norm[:,1]), 'r--', linewidth=2, label='yz-plane')
            grid()
            ylabel('Directivity (dBi)')
            xlabel('Theta (deg)')
            title('Frequency: {} GHz'.format(f_res/1e9))
            legend()

        Zin = port.uf_tot/port.if_tot
        figure()
        plot(f/1e9, np.real(Zin), 'k-', linewidth=2, label='$\Re\{Z_{in}\}$')
        plot(f/1e9, np.imag(Zin), 'r--', linewidth=2, label='$\Im\{Z_{in}\}$')
        grid()
        legend()
        ylabel('Zin (Ohm)')
        xlabel('Frequency (GHz)')

    show()

