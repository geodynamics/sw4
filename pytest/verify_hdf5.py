import numpy as np
import h5py
import struct
import os

os.environ["HDF5_USE_FILE_LOCKING"] = "FALSE"

def read_sac_usgs(fname):
    x = []
    y = []
    z = []
    t = []
    sta = open(fname,'r')
    lines = sta.readlines()
    skip = 0
    flag = 0
    count = 0

    for line in lines:
        if line[0] == '#':
            skip += 1
            continue
        elif flag == 0:
            n = len(lines) - skip
            flag = 1
            x = np.zeros(n)
            y = np.zeros(n)
            z = np.zeros(n)
            t = np.zeros(n)
            
        t[count] = np.float32(line.split()[0])
        x[count] = np.float32(line.split()[1])
        y[count] = np.float32(line.split()[2])
        z[count] = np.float32(line.split()[3])
        count += 1
    sta.close()
    return (np.array(t), np.array(x), np.array(y), np.array(z))

def read_sac_hdf5(fname, staname):
    fid = h5py.File(fname, 'r')
    grp = fid[staname]
    npts = grp['NPTS'][0]
    nsew = grp['ISNSEW'][0]
    delta = fid['DELTA'][0]
    
    if nsew == 1:
        data_names = ['EW', 'NS', 'UP']
        has_nsew = 1
    else:
        data_names = ['X', 'Y', 'Z']
        
    x=np.array(grp[data_names[0]][0:npts])
    y=np.array(grp[data_names[1]][0:npts])
    z=np.array(grp[data_names[2]][0:npts])
    
    if npts <= 0 or delta <=0:
        print('Error with station data, npts = ', npts, ', delta = ', delta)
    origintime = fid['ORIGINTIME'][0]
    t = np.linspace(0, delta*(npts-1), npts)
        
    fid.close()
    return (t, x, y, z)

def read_sw4img(fname):
    img = open(fname,'rb')
    prec = struct.unpack('i', img.read(4))[0]
    npatch = struct.unpack('i', img.read(4))[0]
    t = struct.unpack('d', img.read(8))[0]
    plane = struct.unpack('i', img.read(4))[0]
    xi = struct.unpack('d', img.read(8))[0]
    mode = struct.unpack('i', img.read(4))[0]
    grid_info = struct.unpack('i', img.read(4))[0]
    # Skip create time
    img.read(25)
    
    #print("prec=%d, npatch=%d, t=%f, plane=%d, xi=%f, mode=%d, grid_info=%d" % \
    #      (prec, npatch, t, plane, xi, mode, grid_info))
    
    # Grid size info
    h = np.zeros(npatch, dtype=np.float64)
    zmin = np.zeros(npatch, dtype=np.float64)
    i = np.zeros(npatch, dtype=int)
    ni = np.zeros(npatch, dtype=int)
    j = np.zeros(npatch, dtype=int)
    nj = np.zeros(npatch, dtype=int)
    nelem = 0
    for u in range (0, npatch):
        h[u] = struct.unpack('d', img.read(8))[0]
        zmin[u] = struct.unpack('d', img.read(8))[0]
        i[u] = struct.unpack('i', img.read(4))[0]
        ni[u] = struct.unpack('i', img.read(4))[0]
        j[u] = struct.unpack('i', img.read(4))[0]
        nj[u] = struct.unpack('i', img.read(4))[0]
        nelem += ni[u] * nj[u]
        
        #print("patch %d: h=%f, zmin=%f, i=%d, ni=%d, j=%d, nj=%d" % \
        #      (u, h[u], zmin[u], i[u], ni[u], j[u], nj[u]))

    # Read all patch data
    if prec == 4:
        pdata = struct.unpack(str(nelem)+'f', img.read(prec*nelem))
    elif prec == 8:
        pdata = struct.unpack(str(nelem)+'d', img.read(prec*nelem))
    #print("patch %d: min=%e, max=%e" % (u, np.min(pdata), np.max(pdata)))
    img.close()
    return np.array(pdata)

def read_sw4img_hdf5(fname):
        
    image_h5      = h5py.File(fname, 'r')
    npatch        = image_h5['npatch'][0]
    time          = image_h5['time'][0]
    plane         = image_h5['plane'][0]
    coordinate    = image_h5['coordinate'][0]
    grid_info     = image_h5['gridinfo'][0]
    mode          = image_h5['mode'][0]
    creation_time = str(image_h5.attrs['creationtime'], 'utf-8')

    grid_sizes    = image_h5['grid_size']
    zmins         = image_h5['zmin']
    nis           = image_h5['ni']
    njs           = image_h5['nj']
    
    readz = False
    has_grid = False
    if 'grid' in image_h5.keys():
        has_grid = True
    
    pdata = image_h5['patches']

    return np.array(pdata)


def read_essi(fname):
    essi = h5py.File(fname, 'r')
    data0 = essi["vel_0 ijk layout"][:]
    data1 = essi["vel_1 ijk layout"][:]
    data2 = essi["vel_2 ijk layout"][:]
    
    essi.close()
    return data0, data1, data2


def compare_loh1_fp32_velocity(reference, samples):
    """Compare one 269-sample LOH1 velocity component in m/s."""
    reference = np.asarray(reference, dtype=np.float64)
    samples = np.asarray(samples, dtype=np.float64)
    if reference.shape != (269,) or samples.shape != reference.shape:
        return False
    residual = samples - reference
    if not np.isfinite(reference).all() or not np.isfinite(residual).all():
        return False
    return _loh1_fp32_velocity_limits(
        np.linalg.norm(residual), np.linalg.norm(reference),
        np.max(np.abs(reference)), np.max(np.abs(residual)),
        np.max(np.abs(residual[242:])),
    )


def _loh1_fp32_velocity_limits(error_l2, reference_l2, peak, worst, tail):
    # A zero reference cannot use a relative comparison.
    if peak == 0:
        return worst <= 1e-5
    return (
        error_l2 <= 1e-5 * reference_l2
        and worst <= 1e-5 * peak
        and worst <= 1e-4
        and tail <= 1e-5
    )


def _verify_loh1_fp32_stations(pytest_dir, ref_dir, hdf5_dir, tolerance, angles):
    names = {"sta{:02}".format(i) for i in range(1, 11)}
    try:
        with h5py.File(hdf5_dir + 'sta.h5', 'r') as output, h5py.File(
            os.path.join(pytest_dir, 'hdf5/stations.h5'), 'r'
        ) as template:
            if (
                {name for name in output if isinstance(output[name], h5py.Group)} != names
                or output.attrs['UNIT'] != template.attrs['UNIT']
                or output['DOWNSAMPLE'][0] != 1
                or output['ORIGINTIME'][0] != np.float32(0.36)
            ):
                raise ValueError("unexpected station IDs, units, stride or source origin")
            delta = output['DELTA'][0]
            if not np.isfinite(delta) or delta <= 0:
                raise ValueError("invalid station interval")
            time = np.linspace(0, delta * 268, 269)
            for name in sorted(names):
                group = output[name]
                if (
                    group['ISNSEW'][0] != 0
                    or group['NPTS'][0] != 269
                    or not np.array_equal(group['STX,STY,STZ'][:], template[name]['STX,STY,STZ'][:])
                ):
                    raise ValueError("invalid receiver geometry or count at {}".format(name))
                ref_time, *ref_xyz = read_sac_usgs(ref_dir + name + '.txt')
                if (
                    ref_time.shape != time.shape
                    or not np.isfinite(ref_time).all()
                    or np.max(np.abs(time - ref_time)) > tolerance
                ):
                    raise ValueError("station time data do not match at {}".format(name))
                for axis, reference, (azimuth, inclination) in zip("XYZ", ref_xyz, angles):
                    if group[axis + 'CMPAZ'][0] != azimuth or group[axis + 'CMPINC'][0] != inclination:
                        raise ValueError("unexpected station orientation at {} {}".format(name, axis))
                    if not compare_loh1_fp32_velocity(reference, group[axis][:]):
                        print("FP32 LOH1 station velocity outside tolerance at {} {}".format(name, axis))
                        return False
    except (OSError, KeyError, IndexError, TypeError, ValueError) as exc:
        print("Invalid FP32 LOH1 receiver data: {}".format(exc))
        return False
    return True


def _verify_legacy_stations(ref_dir, hdf5_dir, tolerance):
    nsta = 0
    for i in range(1,11):
        sta_name = 'sta%02d' % i
        #print(sta_name)
        usgs_fname = ref_dir + sta_name + '.txt'
        hdf5_fname = hdf5_dir + 'sta.h5'
        usgs_t, usgs_x, usgs_y, usgs_z = read_sac_usgs(usgs_fname)
        hdf5_t, hdf5_x, hdf5_y, hdf5_z = read_sac_hdf5(hdf5_fname, sta_name)
        if np.max(hdf5_t-usgs_t) > tolerance or np.min(hdf5_t-usgs_t) < -tolerance:
            verify = False
            print ("Station [%s] time data not match!" % sta_name)
            return False
        if np.max(hdf5_x-usgs_x) > tolerance or np.min(hdf5_x-usgs_x) < -tolerance:
            verify = False
            print ("Station [%s] x data not match!" % sta_name)
            print(hdf5_x-usgs_x)
            return False
        if np.max(hdf5_y-usgs_y) > tolerance or np.min(hdf5_y-usgs_y) < -tolerance:
            verify = False
            print ("Station [%s] y data not match!" % sta_name)
            return False
        if np.max(hdf5_z-usgs_z) > tolerance or np.min(hdf5_z-usgs_z) < -tolerance:
            verify = False
            print ("Station [%s] z data not match!" % sta_name)  
            return False
        nsta += 1

    # if verify == 1:
    #     print ('All %d stations data match!' % nsta)

    return True


def _loh1_image_header(reference_file):
    # The pinned binary images are single Cartesian planes beginning at (1, 1).
    with open(reference_file, 'rb') as stream:
        precision, patches, time, plane, coordinate, mode, gridinfo = struct.unpack(
            '=iididii', stream.read(36)
        )
        stream.read(25)  # Creation date
        spacing, zmin, i, ni, j, nj = struct.unpack('=ddiiii', stream.read(32))
    if (
        precision not in (4, 8) or patches != 1 or gridinfo != 0 or (i, j) != (1, 1)
        or ni <= 0 or nj <= 0 or not np.isfinite([time, coordinate, spacing, zmin]).all()
    ):
        raise ValueError("unexpected LOH1 reference image layout")
    return time, {
        'npatch': [patches], 'plane': [plane], 'coordinate': [coordinate],
        'mode': [mode], 'gridinfo': [gridinfo], 'grid_size': [spacing],
        'zmin': [zmin], 'ni': [ni], 'nj': [nj],
    }


def compare_loh1_fp32_image(reference_file, output_file):
    """Check a matched cycle-268 LOH1 velocity plane against its fixed reference."""
    try:
        time, header = _loh1_image_header(reference_file)
        reference = read_sw4img(reference_file)
        with h5py.File(output_file, 'r') as output:
            for key, expected in header.items():
                if not np.array_equal(output[key][:], expected):
                    raise ValueError("image header mismatch for {}".format(key))
            output_time = output['time'][:]
            if (
                output_time.shape != (1,) or not np.isfinite(output_time[0])
                or abs(output_time[0] - time) > 1e-5
            ):
                raise ValueError("image time does not match")
            actual = output['patches'][:]
        count = header['ni'][0] * header['nj'][0]
        if actual.shape != (count,) or reference.shape != actual.shape:
            raise ValueError("image samples do not match the plane dimensions")
        if not np.isfinite(reference).all() or not np.isfinite(actual).all():
            raise ValueError("image samples must be finite")
        peak = np.max(np.abs(reference))
        if peak <= 0:
            raise ValueError("reference image must have a nonzero peak")
        error = np.max(np.abs(actual.astype(np.float64) - reference))
        if error / peak <= 30e-6:
            return True
        print("FP32 LOH1 image {} maximum error {:.6g} ppm exceeds 30 ppm".format(
            output_file, 1e6 * error / peak
        ))
    except (OSError, ValueError, KeyError, IndexError, TypeError, struct.error) as exc:
        print("Invalid FP32 LOH1 image {}: {}".format(output_file, exc))
    return False


def verify(pytest_dir, tolerance, fp32_loh1_angles=None):
    ref_dir = pytest_dir + '/hdf5/loh1-h100-mr-1/'
    hdf5_dir = os.getcwd() + '/loh1-h100-mr-1-hdf5/'
    if fp32_loh1_angles is None:
        if not _verify_legacy_stations(ref_dir, hdf5_dir, tolerance):
            return False
    elif not _verify_loh1_fp32_stations(pytest_dir, ref_dir, hdf5_dir, tolerance, fp32_loh1_angles):
        return False

    fp32_images = ()
    if fp32_loh1_angles is not None:
        from level2_fp32 import LOH1_VELOCITY_IMAGES
        fp32_images = LOH1_VELOCITY_IMAGES
        for name in fp32_images:
            if not compare_loh1_fp32_image(ref_dir + name, hdf5_dir + name + '.h5'):
                return False

    verify = True
    nimg = 0
    for filename in os.listdir(ref_dir):
        if filename.endswith(".sw4img") and filename not in fp32_images:
            nimg += 1
            #print(filename)
            sw4img_file = ref_dir + filename
            h5img_file  = hdf5_dir + filename + '.h5'
            sw4_pdata = read_sw4img(sw4img_file)
            h5_pdata = read_sw4img_hdf5(h5img_file)
            if len(h5_pdata) != len(h5_pdata):
                print("Image sizes are diferent! %d/%d" % (len(sw4_pdata), len(h5_pdata)))
                verify = False
                return False
            else:
                if np.max(h5_pdata-sw4_pdata) > tolerance or np.min(h5_pdata-sw4_pdata) < -tolerance:
                    print ("Image data [%s] does not match!" % sw4img_file)        
                    verify = False
                    return False
                    
    # if verify == 1:
    #     print ('All %d images data match!' % nimg)

    essi_fname = hdf5_dir + 'essioutput.ssi'
    ref_essi_fname = ref_dir + 'essioutput.cycle=000.essi'
    with h5py.File(essi_fname, 'r') as essi_file:
        last_sw4_timestep = essi_file['lastsw4timestep'][0]
        last_output_index = essi_file['lastoutputindex'][0]
    if last_sw4_timestep != 268 or last_output_index != 267:
        print("ESSI progress metadata does not match!",
              last_sw4_timestep, last_output_index)
        return False

    data0, data1, data2 = read_essi(essi_fname)
    ref_data0, ref_data1, ref_data2 = read_essi(ref_essi_fname)
    sum0 = np.sum(data0)
    sum1 = np.sum(data1)
    sum2 = np.sum(data2)
    min0 = np.min(data0)
    min1 = np.min(data1)
    min2 = np.min(data2)
    max0 = np.max(data0)
    max1 = np.max(data1)
    max2 = np.max(data2)

    ref_sum0 = np.sum(ref_data0)
    ref_sum1 = np.sum(ref_data1)
    ref_sum2 = np.sum(ref_data2)
    ref_min0 = np.min(ref_data0)
    ref_min1 = np.min(ref_data1)
    ref_min2 = np.min(ref_data2)
    ref_max0 = np.max(ref_data0)
    ref_max1 = np.max(ref_data1)
    ref_max2 = np.max(ref_data2)
    # larger tolerance for sum data
    if np.absolute(sum0-ref_sum0) > tolerance*1e4 or np.absolute(sum1-ref_sum1) > tolerance*1e4 or np.absolute(sum2-ref_sum2) > tolerance*1e4:
        print ("ESSI data sum not match!", sum0, sum1, sum2)
        return False

    if np.absolute(min0-ref_min0) > tolerance or np.absolute(min1-ref_min1) > tolerance or np.absolute(min2-ref_min2) > tolerance:
        print ("ESSI data min not match!", min0, min1, min2)
        return False

    if np.absolute(max0-ref_max0) > tolerance or np.absolute(max1-ref_max1) > tolerance or np.absolute(max2-ref_max2) > tolerance:
        print ("ESSI data max not match!", max0, max1, max2)
        return False

    return verify

def verify_sac_image(pytest_dir, tolerance):
    ref_dir = pytest_dir + '/hdf5/loh1-h100-mr-1/'
    hdf5_dir = os.getcwd() + '/loh1-h100-mr-1-hdf5/'
    verify = True
    nsta = 0
    for i in range(1,11):
        sta_name = 'sta%02d' % i
        #print(sta_name)
        usgs_fname = ref_dir + sta_name + '.txt'
        hdf5_fname = hdf5_dir + 'sta.h5'
        usgs_t, usgs_x, usgs_y, usgs_z = read_sac_usgs(usgs_fname)
        hdf5_t, hdf5_x, hdf5_y, hdf5_z = read_sac_hdf5(hdf5_fname, sta_name)
        if np.max(hdf5_t-usgs_t) > tolerance or np.min(hdf5_t-usgs_t) < -tolerance:
            verify = False
            print ("Station [%s] time data not match!" % sta_name)
        if np.max(hdf5_x-usgs_x) > tolerance or np.min(hdf5_x-usgs_x) < -tolerance:
            verify = False
            print ("Station [%s] x data not match!" % sta_name)
            print(hdf5_x-usgs_x)
        if np.max(hdf5_y-usgs_y) > tolerance or np.min(hdf5_y-usgs_y) < -tolerance:
            verify = False
            print ("Station [%s] y data not match!" % sta_name)
        if np.max(hdf5_z-usgs_z) > tolerance or np.min(hdf5_z-usgs_z) < -tolerance:
            verify = False
            print ("Station [%s] z data not match!" % sta_name)  
        nsta += 1

    # if verify == 1:
    #     print ('All %d stations data match!' % nsta)

    nimg = 0
    for filename in os.listdir(ref_dir):
        if filename.endswith(".sw4img"):
            nimg += 1
            #print(filename)
            sw4img_file = ref_dir + filename
            h5img_file  = hdf5_dir + filename + '.h5'
            sw4_pdata = read_sw4img(sw4img_file)
            h5_pdata = read_sw4img_hdf5(h5img_file)
            if len(h5_pdata) != len(h5_pdata):
                print("Image sizes are diferent! %d/%d" % (len(sw4_pdata), len(h5_pdata)))
                verify = False
            else:
                if np.max(h5_pdata-sw4_pdata) > tolerance or np.min(h5_pdata-sw4_pdata) < -tolerance:
                    print ("Image data [%s] does not match!" % sw4img_file)        
                    verify = False
            if verify == False:
                break
                    
    # if verify == 1:
    #     print ('All %d images data match!' % nimg)

    return verify
