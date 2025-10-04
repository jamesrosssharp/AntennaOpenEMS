from numpy import linspace

def create_IFA(FDTD, CSX, **kwargs):

    lambda_on_4         = kwargs['lambda_on_4']
    stub_length         = kwargs['stub_length']
    arm_thickness       = kwargs['arm_thickness']
    substrate_thickness = kwargs['substrate_thickness']
    stub_thickness      = kwargs['stub_thickness']
    mesh_res            = kwargs['mesh_res']
    substrate_epsR      = kwargs['substrate_epsR']
    substrate_kappa     = kwargs['substrate_kappa']
    substrate_cells     = kwargs['substrate_cells']
    feed_R              = kwargs['feed_R']
    mesh                = kwargs['mesh']
    feed_pos            = kwargs['feed_pos']
    substrate_width      = kwargs['substrate_width']
    substrate_length     = kwargs['substrate_length']


    eff_l = (lambda_on_4 - stub_length - arm_thickness / 2) / 2


    patch = CSX.AddMetal( 'arm' ) # create a perfect electric conductor (PEC)
    start = [-eff_l, -arm_thickness / 2, substrate_thickness]
    stop  = [ eff_l , arm_thickness / 2, substrate_thickness]
    patch.AddBox(priority=10, start=start, stop=stop) # add a box-primitive to the metal property 'patch'

    FDTD.AddEdges2Grid(dirs='xy', properties=patch, metal_edge_res=mesh_res/2)

    patch = CSX.AddMetal( 'short' ) # create a perfect electric conductor (PEC)
    start = [-eff_l, arm_thickness / 2, substrate_thickness]
    stop  = [-eff_l + stub_thickness , arm_thickness / 2 + stub_length, substrate_thickness]
    patch.AddBox(priority=10, start=start, stop=stop) # add a box-primitive to the metal property 'patch'
    
    FDTD.AddEdges2Grid(dirs='xy', properties=patch, metal_edge_res=mesh_res/2)

    patch = CSX.AddMetal( 'gnd' ) # create a perfect electric conductor (PEC)
    start = [-eff_l, arm_thickness / 2 + stub_length, substrate_thickness]
    stop  = [eff_l , arm_thickness / 2 + stub_length + lambda_on_4, substrate_thickness]
    patch.AddBox(priority=10, start=start, stop=stop) # add a box-primitive to the metal property 'patch'
    
    FDTD.AddEdges2Grid(dirs='xy', properties=patch, metal_edge_res=mesh_res/2)

    substrate = CSX.AddMaterial( 'substrate', epsilon=substrate_epsR, kappa=substrate_kappa)
    start = [-substrate_width/2, -substrate_length/2, 0]
    stop  = [ substrate_width/2,  substrate_length/2, substrate_thickness]
    substrate.AddBox( priority=0, start=start, stop=stop )

    # add extra cells to discretize the substrate thickness
    mesh.AddLine('z', linspace(0,substrate_thickness,substrate_cells+1))

    # apply the excitation & resist as a current source
    start = [feed_pos, arm_thickness / 2, substrate_thickness]
    stop  = [feed_pos, arm_thickness / 2 + stub_length, substrate_thickness]
    port = FDTD.AddLumpedPort(1, feed_R, start, stop, 'y', 1.0, priority=5, edges2grid='xy')

    mesh.SmoothMeshLines('all', mesh_res, 1.6)

    return port
