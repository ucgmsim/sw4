//  SW4 LICENSE
// # ----------------------------------------------------------------------
// # SW4 - Seismic Waves, 4th order
// # ----------------------------------------------------------------------
// # Copyright (c) 2013, Lawrence Livermore National Security, LLC.
// # Produced at the Lawrence Livermore National Laboratory.
// #
// # Written by:
// # N. Anders Petersson (petersson1@llnl.gov)
// # Bjorn Sjogreen      (sjogreen2@llnl.gov)
// #
// # LLNL-CODE-643337
// #
// # All rights reserved.
// #
// # This file is part of SW4, Version: 1.0
// #
// # Please also read LICENCE.txt, which contains "Our Notice and GNU General
// Public License"
// #
// # This program is free software; you can redistribute it and/or modify
// # it under the terms of the GNU General Public License (as published by
// # the Free Software Foundation) version 2, dated June 1991.
// #
// # This program is distributed in the hope that it will be useful, but
// # WITHOUT ANY WARRANTY; without even the IMPLIED WARRANTY OF
// # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the terms and
// # conditions of the GNU General Public License for more details.
// #
// # You should have received a copy of the GNU General Public License
// # along with this program; if not, write to the Free Software
// # Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307, USA
#include <fcntl.h>
#include <unistd.h>

#include <cstring>
#include <ctime>

#include "ESSI3D.h"
#include "ESSI3DHDF5.h"
#include "EW.h"
#include "Require.h"
#include "mpi.h"

int ESSI3D::mPreceedZeros = 0;
int ESSI3D::mNumberOfTimeSteps = -1;

ESSI3D* ESSI3D::nil = static_cast<ESSI3D*>(0);

//-----------------------------------------------------------------------
ESSI3D::ESSI3D(EW* a_ew, const std::string& filePrefix, int dumpInterval,
               int bufferInterval, float_sw4 coordBox[6], float_sw4 depth,
               int precision, int compressionMode, double compressionPar)
    : mEW(a_ew),
      mFilePrefix(filePrefix),
      mFileName(""),
      m_isDefinedMPIWriters(false),
      m_memallocated(false),
      m_fileOpen(false),
      m_ihavearray(false),
      m_hdf5_time(0),
      m_cycle(-1),
      m_dumpInterval(-1),
      m_bufferInterval(1),
      m_nbufstep(0),
      mDepth(depth),
      m_precision(precision),
      m_compressionMode(compressionMode),
      m_compressionPar(compressionPar),
      m_hdf5helper(NULL),
      m_allGrids(false),
      m_magnitude(false),
      m_bufferDefaulted(false),
      m_bufferBytes(0),
      m_grid(-1),
      m_group(""),
      m_parent(NULL) {
  // volimage subdomain x,y corner coordinates
  for (int d = 0; d < 2 * 2; d++) mCoordBox[d] = coordBox[d];

  set_dump_interval(dumpInterval);
  set_buffer_interval(bufferInterval);

  MPI_Comm_rank(a_ew->m_cartesian_communicator, &m_rank);
}

//-----------------------------------------------------------------------
ESSI3D::~ESSI3D() {
  if (m_memallocated) {
    if (m_precision == 4) {
      for (int i = 0; i < ncomp(); i++) delete[] m_floatField[i];
      delete[] m_floatField;
    } else if (m_precision == 8) {
      for (int i = 0; i < ncomp(); i++) delete[] m_doubleField[i];
      delete[] m_doubleField;
    }
  }

  if (m_hdf5helper != NULL) delete m_hdf5helper;
  for (size_t c = 0; c < m_children.size(); c++) delete m_children[c];
}

//-----------------------------------------------------------------------
ESSI3D* ESSI3D::make_child(int g) {
  ESSI3D* c = new ESSI3D(mEW, mFilePrefix, m_dumpInterval, m_bufferInterval,
                         mCoordBox, mDepth, m_precision, m_compressionMode,
                         m_compressionPar);
  c->m_grid = g;
  c->m_magnitude = m_magnitude;
  c->m_parent = this;
  std::stringstream grp;
  grp << "grid" << g << "/";
  c->m_group = grp.str();
  return c;
}

//-----------------------------------------------------------------------
void ESSI3D::set_ntimestep(int ntimestep) {
  m_ntimestep = ntimestep;
  for (size_t c = 0; c < m_children.size(); c++)
    m_children[c]->set_ntimestep(ntimestep);
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_restart(bool is_restart) {
  m_isRestart = is_restart;
  for (size_t c = 0; c < m_children.size(); c++)
    m_children[c]->set_restart(is_restart);
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_dump_interval(int a_dumpInterval) {
  if (a_dumpInterval > 0) m_dumpInterval = a_dumpInterval;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_buffer_interval(int a_bufferInterval) {
  if (a_bufferInterval > 0) m_bufferInterval = a_bufferInterval;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::setup() {
  bool debug = false;
  /* debug = true; */

  if (m_grid < 0) m_grid = mEW->mNumberOfGrids - 1;  // top grid
  compute_window();

  if (debug && (m_rank == 0)) {
    cout << "Global index range:"
         << " i=(" << mGlobalDims[0] << " , " << mGlobalDims[1] << "), j=("
         << mGlobalDims[2] << " , " << mGlobalDims[3] << "), k=("
         << mGlobalDims[4] << " , " << mGlobalDims[5] << ")" << '\n';
  }

  if (debug)
    cout << "ESSI3D rank: " << m_rank << ", local index range: i=("
         << mWindow[0] << " , " << mWindow[1] << "), j=(" << mWindow[2] << " , "
         << mWindow[3] << "), k=(" << mWindow[4] << " , " << mWindow[5] << ")"
         << '\n';

  if (m_ihavearray) {
    size_t npts = ((size_t)(mWindow[1] - mWindow[0]) + 1) *
                  ((mWindow[3] - mWindow[2]) + 1) *
                  ((mWindow[5] - mWindow[4]) + 1);
    npts *= m_bufferInterval;
    m_bufferBytes = npts * ncomp() * m_precision;

    if (m_precision == 4) {
      m_floatField = new float*[3];
      for (int i = 0; i < ncomp(); i++) m_floatField[i] = new float[npts];
    } else if (m_precision == 8) {
      m_doubleField = new double*[3];
      for (int i = 0; i < ncomp(); i++) m_doubleField[i] = new double[npts];
    }
  } else {
    if (m_precision == 4) {
      m_floatField = new float*[3];
      for (int i = 0; i < ncomp(); i++) m_floatField[i] = new float[1];
    } else if (m_precision == 8) {
      m_doubleField = new double*[3];
      for (int i = 0; i < ncomp(); i++) m_doubleField[i] = new double[1];
    }
  }
  m_memallocated = true;

  // grids=all: one child per grid below the top grid that has at least one
  // layer within the requested depth. Grids are nested, deepest has index 0.
  if (m_allGrids && m_parent == NULL) {
    for (int g = m_grid - 1; g >= 0; g--) {
      ESSI3D* c = make_child(g);
      if (!c->compute_window()) {
        delete c;
        continue;
      }
      c->setup();
      m_children.push_back(c);
    }
  }

  // One line per ssioutput: effective bufferInterval and buffer memory
  if (m_parent == NULL) {
    double mine = (double)m_bufferBytes, maxb, sumb;
    for (size_t c = 0; c < m_children.size(); c++)
      mine += (double)m_children[c]->m_bufferBytes;
    MPI_Allreduce(&mine, &maxb, 1, MPI_DOUBLE, MPI_MAX,
                  mEW->m_cartesian_communicator);
    MPI_Allreduce(&mine, &sumb, 1, MPI_DOUBLE, MPI_SUM,
                  mEW->m_cartesian_communicator);
    if (m_rank == 0)
      printf(
          "ssioutput file=%s.ssi: grids=%s (%d written), mode=%s, "
          "bufferInterval=%d%s, buffer memory max %.1f MB per rank, %.1f MB "
          "total\n",
          mFilePrefix.c_str(), m_allGrids ? "all" : "top",
          (int)m_children.size() + 1, m_magnitude ? "mag" : "vel",
          m_bufferInterval,
          m_bufferDefaulted ? " (set from 1 because compression is on)" : "",
          maxb / 1048576.0, sumb / 1048576.0);
  }
  return;
}

//-----------------------------------------------------------------------
// Map the lateral box and depth onto the index space of grid m_grid.
// Returns false if no layer of the grid lies above the requested depth
// (never for the top grid, which keeps the legacy behaviour).
bool ESSI3D::compute_window() {
  int g = m_grid;
  m_ihavearray = true;               // gets negated if we don't, below
  for (int dim = 0; dim < 2; dim++)  // i,j dims only
  {
    int boxStart = (int)floor(mCoordBox[2 * dim] / mEW->mGridSize[g]) + 1;
    int boxEnd = (int)ceil(mCoordBox[2 * dim + 1] / mEW->mGridSize[g]) + 1;
    // Bound it into valid indices
    int indexMax = (dim == 0) ? mEW->m_global_nx[g] : mEW->m_global_ny[g];
    mGlobalDims[2 * dim] = max(1, min(boxStart, indexMax));
    mGlobalDims[2 * dim + 1] = max(1, min(boxEnd, indexMax));
    // cout << "ESSI3D index ranges: x[" << dim << "] = ("
    //   << boxStart << " , " << boxEnd << ")" << endl;
    int ixStart = (dim == 0) ? mEW->m_iStartInt[g] : mEW->m_jStartInt[g];
    int ixEnd = (dim == 0) ? mEW->m_iEndInt[g] : mEW->m_jEndInt[g];
    // Check if the output box indices intersect with this proc's
    if (m_ihavearray && (boxStart <= ixEnd) && (boxEnd >= ixStart)) {
      mWindow[2 * dim] = max(ixStart, min(boxStart, ixEnd));
      mWindow[2 * dim + 1] = max(ixStart, min(boxEnd, ixEnd));
    } else {
      m_ihavearray = false;
    }
  }

  // In k direction, guestimate the index for the requested depth
  int kmax = (int)ceil(mDepth / mEW->mGridSize[g]) + 1;
  if (g != mEW->mNumberOfGrids - 1) {
    // Lower grids: k=1 is at the grid's top, z = m_zmin[g] (nominal for a
    // curvilinear grid). Skip grids that start at or below the depth.
    if (mDepth <= mEW->m_zmin[g]) return false;
    kmax = (int)ceil((mDepth - mEW->m_zmin[g]) / mEW->mGridSize[g]) + 1;
  }
  mGlobalDims[4] = mEW->m_kStartInt[g];
  mGlobalDims[5] = min(kmax, mEW->m_kEndInt[g]);
  if (m_ihavearray) {
    mWindow[4] = mGlobalDims[4];
    mWindow[5] = mGlobalDims[5];
  } else {
    for (int dim = 0; dim < 3; dim++) {
      mWindow[2 * dim] = 0;
      mWindow[2 * dim + 1] = -1;
    }
  }
  return true;
}

//-----------------------------------------------------------------------
void ESSI3D::define_pio() { return; }

//-----------------------------------------------------------------------
void ESSI3D::setSteps(int a_steps) {
  mNumberOfTimeSteps = a_steps;
  char buffer[50];
  mPreceedZeros = snprintf(buffer, 50, "%d", a_steps);
  return;
}

//-----------------------------------------------------------------------
double ESSI3D::getHDF5Timings() {
  return m_hdf5_time;  // Note just for this rank & file instance
}

//-----------------------------------------------------------------------
void ESSI3D::update_image(int a_cycle, float_sw4 a_time, float_sw4 a_dt,
                          vector<Sarray>& a_U, std::string& a_path,
                          Sarray& a_Z) {
#ifdef USE_HDF5
  int o_cycle = a_cycle;
  double hdf5_time = MPI_Wtime();
  if (!m_fileOpen)  // must be first call, open file and write
    open_vel_file(a_cycle, a_path, a_time, a_Z);

  if (m_dumpInterval != -1) {
    if (a_cycle % m_dumpInterval != 0 && a_cycle != mNumberOfTimeSteps) return;
    a_cycle /= m_dumpInterval;
  }

  write_image_hdf5(a_cycle, a_path, a_time, a_U);

  if (o_cycle == mNumberOfTimeSteps)  // last time step
    close_vel_file();

  m_hdf5_time += (MPI_Wtime() - hdf5_time);
#else
  if (m_rank == 0)
    std::cout << "Using SSI output but SW4 is not compiled with HDF5"
              << std::endl;
#endif
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::force_write_image(float_sw4 a_time, int a_cycle,
                               vector<Sarray>& a_U, std::string& a_path,
                               Sarray& a_Z) {
#ifdef USE_HDF5
  double hdf5_time = MPI_Wtime();
  open_vel_file(a_cycle, a_path, a_time, a_Z);
  write_image_hdf5(a_cycle, a_path, a_time, a_U);
  close_vel_file();
  m_hdf5_time += (MPI_Wtime() - hdf5_time);
#else
  if (m_rank == 0)
    std::cout << "Using SSI output but SW4 is not compiled with HDF5"
              << std::endl;
#endif
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::compute_image(Sarray& a_A, int a_comp, int cycle) {
  int g = m_grid;

  int il = mEW->m_iStart[g];
  int iu = mEW->m_iEnd[g];
  int jl = mEW->m_jStart[g];
  int ju = mEW->m_jEnd[g];
  int kl = mEW->m_kStart[g];
  int ku = mEW->m_kEnd[g];

  // int niw = (mWindow[1]-mWindow[0])+1;
  // int nijw=niw*((mWindow[3]-mWindow[2])+1);
  size_t nkw = (mWindow[5] - mWindow[4]) + 1;
  size_t njkw = nkw * ((mWindow[3] - mWindow[2]) + 1);
  size_t nijkw = njkw * ((mWindow[1] - mWindow[0]) + 1);
  const int c = a_comp + 1;  // a_A array is 1-based
#pragma omp parallel for
  for (int k = mWindow[4]; k <= mWindow[5]; k++)
    for (int j = mWindow[2]; j <= mWindow[3]; j++)
      for (int i = mWindow[0]; i <= mWindow[1]; i++) {
        // HDF5 expects k major, then j, i
        // size_t ind = (i-mWindow[0])+niw*(j-mWindow[2])+nijw*(k-mWindow[4]);
        size_t ind =
            njkw * (i - mWindow[0]) + nkw * (j - mWindow[2]) + (k - mWindow[4]);
        ind += m_nbufstep * nijkw;
        if (m_precision == 4)
          m_floatField[a_comp][ind] = (float)a_A(c, i, j, k);
        else if (m_precision == 8)
          m_doubleField[a_comp][ind] = (double)a_A(c, i, j, k);
      }

  return;
}

//-----------------------------------------------------------------------
// mode=mag: |u| at every node of the window, into buffer 0
void ESSI3D::compute_magnitude(Sarray& a_A) {
  size_t nkw = (mWindow[5] - mWindow[4]) + 1;
  size_t njkw = nkw * ((mWindow[3] - mWindow[2]) + 1);
  size_t nijkw = njkw * ((mWindow[1] - mWindow[0]) + 1);
#pragma omp parallel for
  for (int k = mWindow[4]; k <= mWindow[5]; k++)
    for (int j = mWindow[2]; j <= mWindow[3]; j++)
      for (int i = mWindow[0]; i <= mWindow[1]; i++) {
        size_t ind = njkw * (i - mWindow[0]) + nkw * (j - mWindow[2]) +
                     (k - mWindow[4]) + m_nbufstep * nijkw;
        float_sw4 u0 = a_A(1, i, j, k), u1 = a_A(2, i, j, k),
                  u2 = a_A(3, i, j, k);
        float_sw4 mag = sqrt(u0 * u0 + u1 * u1 + u2 * u2);
        if (m_precision == 4)
          m_floatField[0][ind] = (float)mag;
        else if (m_precision == 8)
          m_doubleField[0][ind] = (double)mag;
      }
}

//-----------------------------------------------------------------------
void ESSI3D::compute_file_suffix(int cycle, std::stringstream& fileSuffix) {
  fileSuffix << mFilePrefix << "."
             << "ssi";
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::write_image(int cycle, std::string& path, float_sw4 t,
                         Sarray& a_Z) {
  return;
}

#ifdef USE_HDF5
void ESSI3D::new_helper(const std::string& fname) {
  int window[6], global[3];
  for (int d = 0; d < 3; d++) {
    window[2 * d] = (m_ihavearray) ? (mWindow[2 * d] - mGlobalDims[2 * d]) : 0;
    window[2 * d + 1] =
        (m_ihavearray) ? (mWindow[2 * d + 1] - mGlobalDims[2 * d]) : -1;
    global[d] = mGlobalDims[2 * d + 1] - mGlobalDims[2 * d] + 1;
  }
  if (m_hdf5helper != NULL) delete m_hdf5helper;
  m_hdf5helper = new ESSI3DHDF5(fname, global, window, m_ihavearray,
                                m_precision, m_group);
  m_hdf5helper->set_ihavearray(m_ihavearray);
  m_hdf5helper->set_magnitude(m_magnitude);
}

void ESSI3D::init_vel(bool closeFile) {
  int nstep = m_ntimestep;
  if (m_dumpInterval > 0) nstep = (int)ceil(m_ntimestep / m_dumpInterval);
  if (m_compressionMode > 0)
    m_hdf5helper->init_write_vel(m_isRestart, nstep, m_compressionMode,
                                 m_compressionPar, m_bufferInterval, closeFile);
  else
    m_hdf5helper->init_write_vel(m_isRestart, nstep, 0, 0.0, m_bufferInterval,
                                 closeFile);
}

void ESSI3D::write_grid_attributes() {
  int g = m_grid;
  double h = mEW->mGridSize[g];
  bool curvi = mEW->topographyExists() && g >= mEW->mNumberOfCartesianGrids;
  int istart[3], icount[3];
  double origin[3];
  // Nominal z of k=1: 0 for the top grid (legacy "ESSI xyz origin"),
  // m_zmin[g] for the grids below it.
  double z0 = (g == mEW->mNumberOfGrids - 1) ? 0.0 : mEW->m_zmin[g];
  for (int d = 0; d < 3; d++) {
    istart[d] = mGlobalDims[2 * d];
    icount[d] = mGlobalDims[2 * d + 1] - mGlobalDims[2 * d] + 1;
    origin[d] = (mGlobalDims[2 * d] - 1) * h;
  }
  origin[2] += z0;
  double zfirst = origin[2];
  double zlast = origin[2] + (icount[2] - 1) * h;
  if (m_parent == NULL) {
    std::vector<int> grids;
    for (int c = (int)m_children.size() - 1; c >= 0; c--)
      grids.push_back(m_children[c]->m_grid);
    grids.push_back(g);
    m_hdf5helper->write_root_attributes((int)grids.size(), grids, g);
  }
  m_hdf5helper->write_grid_attributes(g, h, istart, icount, origin, curvi,
                                      zfirst, zlast);
}

void ESSI3D::open_vel_file(int a_cycle, std::string& a_path, float_sw4 a_time,
                           Sarray& a_Z) {
  bool debug = false;
  /* debug = true; */
  MPI_Comm comm = mEW->m_cartesian_communicator;

  bool is_root = true;
  int g = mEW->mNumberOfGrids - 1;

  std::stringstream s, fileSuffix;
  compute_file_suffix(a_cycle, fileSuffix);
  if (a_path != ".") s << a_path;
  s << fileSuffix.str();  // string 's' is the file name including path
  new_helper(s.str());
  for (size_t c = 0; c < m_children.size(); c++)
    m_children[c]->new_helper(s.str());

  if (debug && (m_rank == 0))
    cout << "Create/open hdf5 file: " << m_hdf5helper->filename() << endl;

  double hdf5_time = MPI_Wtime();

  if (m_rank == 0) {
    m_hdf5helper->create_file(m_isRestart, is_root);

    // Write header metadata
    double h = mEW->mGridSize[g];
    double lonlat_origin[2] = {mEW->getLonOrigin(), mEW->getLatOrigin()};
    double origin[3];
    for (int d = 0; d < 3; d++)
      origin[d] = (mGlobalDims[2 * d] - 1) * h;  // low end of each index range
    double az = mEW->getGridAzimuth();
    double dt = mEW->getTimeStep();

    if (!m_isRestart) {
      m_hdf5helper->write_header(h, lonlat_origin, az, origin, a_cycle, a_time,
                                 dt);
      if (m_allGrids) write_grid_attributes();
    }
    for (size_t c = 0; c < m_children.size(); c++) {
      m_children[c]->m_hdf5helper->set_file_id(m_hdf5helper->file_id());
      if (!m_isRestart) m_children[c]->write_grid_attributes();
    }
    if (debug)
      cout << "Creating hdf5 velocity fields..." << endl;
  }

  MPI_Barrier(comm);

  // Rank 0 creates the datasets with the file open serially; the last
  // helper closes it.
  init_vel(m_children.empty());
  for (size_t c = 0; c < m_children.size(); c++)
    m_children[c]->init_vel(c + 1 == m_children.size());

  MPI_Barrier(comm);

  is_root = false;
  m_hdf5helper->create_file(true, is_root);

  m_nbufstep = 0;
  m_fileOpen = true;
  for (size_t c = 0; c < m_children.size(); c++) {
    m_children[c]->m_hdf5helper->set_file_id(m_hdf5helper->file_id());
    m_children[c]->m_nbufstep = 0;
  }

  if (!m_isRestart) {
    // Write z coodinates if has topo
    if (mEW->topographyExists()) {
      compute_image(a_Z, 0, 0);
      if (m_precision == 4)
        m_hdf5helper->write_topo(m_floatField[0]);
      else if (m_precision == 8)
        m_hdf5helper->write_topo(m_doubleField[0]);
    }
    // ... and for the curvilinear grids below the top one
    for (size_t i = 0; i < m_children.size(); i++) {
      ESSI3D* c = m_children[i];
      if (!mEW->topographyExists() || c->m_grid < mEW->mNumberOfCartesianGrids)
        continue;
      c->compute_image(mEW->mZ[c->m_grid], 0, 0);
      if (m_precision == 4)
        c->m_hdf5helper->write_topo(c->m_floatField[0]);
      else if (m_precision == 8)
        c->m_hdf5helper->write_topo(c->m_doubleField[0]);
    }
  }

  m_hdf5_time += (MPI_Wtime() - hdf5_time);

  return;
}

void ESSI3D::finalize_hdf5() {
  m_hdf5helper->finalize_hdf5();
  return;
}

void ESSI3D::close_vel_file() {
  if (m_fileOpen) {
    m_hdf5helper->close_file();
    m_fileOpen = false;
    for (size_t c = 0; c < m_children.size(); c++)
      m_children[c]->m_hdf5helper->set_file_id(0);
  }
  return;
}

void ESSI3D::write_image_hdf5(int cycle, std::string& path, float_sw4 t,
                              vector<Sarray>& a_U) {
  int g = m_grid;
  int doWrite = 0;
  bool debug = false;
  /* debug = true; */

  for (int i = 0; i < ncomp(); i++) {
    int nstep = (int)floor(m_ntimestep / m_dumpInterval);
    if (m_magnitude)
      compute_magnitude(a_U[g]);
    else
      compute_image(a_U[g], i, cycle);
    if (cycle > 0 &&
        (m_nbufstep == m_bufferInterval - 1 || cycle == nstep)) {
      if (m_precision == 4)
        m_hdf5helper->write_vel((void*)m_floatField[i], i, cycle,
                                m_nbufstep + 1);
      else if (m_precision == 8)
        m_hdf5helper->write_vel((void*)m_doubleField[i], i, cycle,
                                m_nbufstep + 1);

      doWrite++;
    }
  }

  m_nbufstep++;
  m_nbufstep %= m_bufferInterval;

  if (!(doWrite == ncomp() || doWrite == 0))
    fprintf(stderr,
            "Error with essioutput write_image_hdf5, not all variables are "
            "written correctly!\n");

  if (doWrite == ncomp()) {
    if (debug)
      fprintf(stderr, "Rank %d: write_image_hdf5 cycle=%d/%d, m_nbufstep=%d\n",
              m_rank, cycle, m_ntimestep, m_nbufstep);
    m_nbufstep = 0;
  }

  for (size_t c = 0; c < m_children.size(); c++)
    m_children[c]->write_image_hdf5(cycle, path, t, a_U);
  return;
}
#endif  // ifdef USE_HDF5
