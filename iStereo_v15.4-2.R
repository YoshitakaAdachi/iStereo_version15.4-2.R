# =========================================================================
# iStereo V15.4-2 - Active GA parameters and single-crystal orientation
# Native OpenGL images still run in isolated processes (v15.1).
# R indices p1:8 = mean radius, log SD, z/x, y/x (oblate: z/x),
# theta, psi, phi, perturbation SD. Angles are in radians internally.
# Single crystal: R_base = Rz(phi) Ry(theta) Rz(psi).
# Polycrystal: p5 is the tilt limit; phi and psi are sampled per grain.
# Use a dedicated output folder. As in v15.1, its contents are erased.
# Cancelling the folder selection uses the current working directory.
# Based on v13.1
# =========================================================================

if (length(dev.list()) > 0) {
  graphics.off()
}
while (rgl::rgl.cur() > 0) {
  rgl::close3d()
}

rm(list = ls())
cat("\014")

version <- "V15.4"
date <- Sys.Date()
software <- paste0("iStereo_", version, "_", date)

# ========================================================================
# --- SECTION 0: GRAIN BOUNDARY & MICROSTRUCTURE CONTROL PANEL ---
# ========================================================================
IS_SINGLE_CRYSTAL    <- TRUE   # TRUE: Single Crystal Mode / FALSE: Polycrystal Mode
MATRIX_GRAIN_MEAN_D  <- 300.0   # Target mean matrix grain diameter [pixel] (Ignored if Single Crystal)
GB_PRECIPITATE_RATIO <- 0      # Target ratio of precipitates residing on grain boundaries (0.0 to 1.0)
GB_TOLERANCE_WIDTH   <- 10.0    # Half-width of grain boundary layer zone [pixel]
MATRIX_ALPHA         <- 0.15    # Transparency level for matrix grains in 3D
SHOW_GB_LINES        <- TRUE    # Display grain boundary wireframes in 3D

# --- Isolated native OpenGL 3D saving ---
RGL_RENDER_TIMEOUT_SEC <- 120L  # Maximum seconds per PNG child process
RGL_KEEP_RENDER_DATA   <- TRUE  # Keep RDS for exact re-rendering; always kept on failure

# --- Auto Override for Single Crystal Mode ---
if (isTRUE(IS_SINGLE_CRYSTAL)) {
  SHOW_GB_LINES        <- FALSE
  GB_PRECIPITATE_RATIO <- 0  # Match the single-crystal particle generator in Section 5.
  MATRIX_ALPHA         <- 0.0
  cat(" >> Mode: SINGLE CRYSTAL (Grain Boundary dynamics disabled)\n")
} else {
  cat(" >> Mode: POLYCRYSTAL (Voronoi Grain Dynamics enabled)\n")
}
# =========================================================================

# --- Load Libraries ---
library(rgl)
library(parallel)
library(doParallel)
library(png)
library(GA)
library(EBImage)
library(tcltk)
library(matrixStats)
library(ggplot2)
library(stats)
library(ggrepel)
library(ggforce)
library(grid)
library(beepr)
library(gridExtra)
library(Rcpp)
library(geometry)
library(pracma)

if (!requireNamespace("callr", quietly = TRUE)) {
  stop('The isolated RGL renderer requires callr. Run install.packages("callr") once, then restart.')
}

# =========================================================================
# --- Section 1: Function ---
# =========================================================================

# --- Pure Monte Carlo C++ Simulation Engine (Single Crystal & Polycrystal) ---
rcpp_mc_core_code <- '
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
List run_mc_simulation_cpp(
  int total_samples, double mu, double sig, NumericVector p_vec, std::string shape_mode,
  NumericVector active_slices, double lim,
  NumericVector t_ang_bulk, NumericVector t_ang_gb,
  NumericVector t_maj_bulk, NumericVector t_maj_gb,
  NumericVector t_min_bulk, NumericVector t_min_gb,
  NumericVector t_fa_bulk,  NumericVector t_fa_gb,
  NumericVector t_d_bulk,   NumericVector t_d_gb,
  NumericVector t_ar_bulk,  NumericVector t_ar_gb,
  NumericVector t_ang_sd_bulk, NumericVector t_ang_sd_gb,
  double n_limit, double gb_ratio = 0.0, int n_grains = 20, double diameter_min_area = 10.0
) {
  double sum_area_b[3] = {0}, sum_area_g[3] = {0};
  double dn[3] = {0}, dm[3] = {0}, m2[3] = {0};
  double sum_maj_b[3]  = {0}, sum_maj_g[3]  = {0};
  double sum_min_b[3]  = {0}, sum_min_g[3]  = {0};
  double sum_ar_b[3]   = {0}, sum_ar_g[3]   = {0};
  int count_b[3]       = {0}, count_g[3]       = {0};
  
  int count_ang_valid_b[3] = {0}, count_ang_valid_g[3] = {0};
  
  std::vector<double> ang_list_b_s1, ang_list_b_s2, ang_list_b_s3;
  std::vector<double> ang_list_g_s1, ang_list_g_s2, ang_list_g_s3;
  
  double p3 = p_vec[2], p4 = p_vec[3];
  double theta_p = p_vec[4], psi_p = p_vec[5], phi_p = p_vec[6], k_p = p_vec[7];
  
  int effective_grains = (n_grains < 1) ? 1 : n_grains;
  
  // Pre-generate Grain Base Rotation Matrices
  std::vector<std::vector<std::vector<double>>> R_grains(effective_grains, std::vector<std::vector<double>>(3, std::vector<double>(3, 0.0)));
  for (int g = 0; g < effective_grains; ++g) {
    // Section 4 passes exactly one grain in single-crystal mode and >= 4 otherwise.
    // R indices [5,6,7] correspond to C++ [4,5,6] = theta, psi, phi.
       double g_theta, g_phi, g_psi;
    if (effective_grains == 1) {
      g_theta = theta_p;
      g_phi   = phi_p;
      g_psi   = psi_p;
    } else {
      if (theta_p <= 0.0) {
        g_theta = 0.0;
      } else if (theta_p >= M_PI) {
        g_theta = std::acos(R::runif(-1.0, 1.0));
      } else {
        double cos_min = std::cos(theta_p);
        g_theta = std::acos(R::runif(cos_min, 1.0));
      }
      g_phi = R::runif(0.0, 2.0 * M_PI);
      g_psi = R::runif(0.0, 2.0 * M_PI);
    }

    double c_ph = std::cos(g_phi), s_ph = std::sin(g_phi);
    double c_th = std::cos(g_theta), s_th = std::sin(g_theta);
    double c_ps = std::cos(g_psi), s_ps = std::sin(g_psi);
    
    R_grains[g][0][0] =  c_ph * c_th * c_ps - s_ph * s_ps;
    R_grains[g][0][1] = -c_ph * c_th * s_ps - s_ph * c_ps;
    R_grains[g][0][2] =  c_ph * s_th;
    
    R_grains[g][1][0] =  s_ph * c_th * c_ps + c_ph * s_ps;
    R_grains[g][1][1] = -s_ph * c_th * s_ps + c_ph * c_ps;
    R_grains[g][1][2] =  s_ph * s_th;
    
    R_grains[g][2][0] = -s_th * c_ps;
    R_grains[g][2][1] =  s_th * s_ps;
    R_grains[g][2][2] =  c_th;
  }
  
  // A zero-particle call checks the actual C++ rotation against Section 5
  // without drawing any single-crystal particle or changing the RNG stream.
  if (total_samples == 0 && effective_grains == 1) {
    const auto& A = R_grains[0];
    return List::create(Named("base_row_major") = NumericVector::create(
      A[0][0], A[0][1], A[0][2], A[1][0], A[1][1], A[1][2],
      A[2][0], A[2][1], A[2][2]));
  }

  for (int i = 0; i < total_samples; ++i) {
    bool is_on_gb = (gb_ratio > 0.0) && (R::runif(0, 1) <= gb_ratio);
    double z = R::rnorm(0, 1);
    double base_r = std::exp(mu + sig * z);
    
    double rx = base_r, ry = base_r, rz = base_r;
    if (shape_mode == "oblate") {
      rz = base_r * p4;
    } else if (shape_mode == "prolate") {
      rz = base_r * p3;
    } else if (shape_mode == "triaxial") {
      ry = base_r * p4;
      rz = base_r * p3;
    }
    
    double max_r = std::max(rx, std::max(ry, rz));
    double R_f[3][3] = {0};
    
    if (is_on_gb) {
      double cos_norm = R::runif(-1.0, 1.0);
      double sin_norm = std::sqrt(std::max(0.0, 1.0 - cos_norm * cos_norm));
      double phi_norm = R::runif(0.0, 2.0 * M_PI);
      
      double nx = sin_norm * std::cos(phi_norm);
      double ny = sin_norm * std::sin(phi_norm);
      double nz = cos_norm;
      
      double ux, uy, uz;
      if (std::abs(nz) < 0.9) {
        ux = -ny; uy = nx; uz = 0.0;
      } else {
        ux = 0.0; uy = -nz; uz = ny;
      }
      double len_u = std::sqrt(ux*ux + uy*uy + uz*uz);
      ux /= len_u; uy /= len_u; uz /= len_u;
      
      double vx = ny * uz - nz * uy;
      double vy = nz * ux - nx * uz;
      double vz = nx * uy - ny * ux;
      
      double phi_in_plane = R::runif(0.0, 2.0 * M_PI);
      double c_ip = std::cos(phi_in_plane), s_ip = std::sin(phi_in_plane);
      
      double maj_x = c_ip * ux + s_ip * vx;
      double maj_y = c_ip * uy + s_ip * vy;
      double maj_z = c_ip * uz + s_ip * vz;
      
      double R_gb_local[3][3] = {0};
      if (shape_mode == "oblate") {
        R_gb_local[0][2] = nx;    R_gb_local[1][2] = ny;    R_gb_local[2][2] = nz;
        R_gb_local[0][0] = maj_x; R_gb_local[1][0] = maj_y; R_gb_local[2][0] = maj_z;
        R_gb_local[0][1] = ny*maj_z - nz*maj_y;
        R_gb_local[1][1] = nz*maj_x - nx*maj_z;
        R_gb_local[2][1] = nx*maj_y - ny*maj_x;
      } else {
        R_gb_local[0][2] = maj_x; R_gb_local[1][2] = maj_y; R_gb_local[2][2] = maj_z;
        R_gb_local[0][0] = nx;    R_gb_local[1][0] = ny;    R_gb_local[2][0] = nz;
        R_gb_local[0][1] = maj_y*nz - maj_z*ny;
        R_gb_local[1][1] = maj_z*nx - maj_x*nz;
        R_gb_local[2][1] = maj_x*ny - maj_y*nx;
      }
      
      int assigned_g = (effective_grains == 1) ? 0 : (int)R::runif(0, effective_grains);
      for(int r=0; r<3; ++r) {
        for(int c=0; c<3; ++c) {
          for(int k=0; k<3; ++k) {
            R_f[r][c] += R_gb_local[r][k] * R_grains[assigned_g][k][c];
          }
        }
      }
    } else {
      int assigned_g = (effective_grains == 1) ? 0 : (int)R::runif(0, effective_grains);
      double da = R::rnorm(0, k_p), db = R::rnorm(0, k_p), dc = R::rnorm(0, k_p);
      double c_a = std::cos(da), s_a = std::sin(da);
      double c_b = std::cos(db), s_b = std::sin(db);
      double c_c = std::cos(dc), s_c = std::sin(dc);
      
      double R_p[3][3];
      R_p[0][0] = c_c * c_b;
      R_p[0][1] = c_c * s_b * s_a - s_c * c_a;
      R_p[0][2] = c_c * s_b * c_a + s_c * s_a;
      
      R_p[1][0] = s_c * c_b;
      R_p[1][1] = s_c * s_b * s_a + c_c * c_a;
      R_p[1][2] = s_c * s_b * c_a - c_c * s_a;
      
      R_p[2][0] = -s_b;
      R_p[2][1] = c_b * s_a;
      R_p[2][2] = c_b * c_a;
      
      for(int r=0; r<3; ++r) {
        for(int c=0; c<3; ++c) {
          for(int k=0; k<3; ++k) {
            R_f[r][c] += R_grains[assigned_g][r][k] * R_p[k][c];
          }
        }
      }
    }
    
    double inv_r2[3] = {1.0/(rx*rx), 1.0/(ry*ry), 1.0/(rz*rz)};
    double M[3][3] = {0};
    for(int r=0; r<3; ++r) {
      for(int c=0; c<3; ++c) {
        M[r][c] = R_f[r][0]*inv_r2[0]*R_f[c][0] + R_f[r][1]*inv_r2[1]*R_f[c][1] + R_f[r][2]*inv_r2[2]*R_f[c][2];
      }
    }
    
    for (int a_k = 0; a_k < active_slices.size(); ++a_k) {
      int a_idx = (int)active_slices[a_k] - 1; 
      if (a_idx < 0 || a_idx > 2) continue;
      
      double h = R::runif(-lim, lim);
      if (std::abs(h) > max_r) continue;
      
      int n_id, idx1, idx2;
      if (a_idx == 0)      { n_id = 2; idx1 = 0; idx2 = 1; }
      else if (a_idx == 1) { n_id = 0; idx1 = 1; idx2 = 2; }
      else                 { n_id = 1; idx1 = 0; idx2 = 2; }
      
      double M_sub[2][2] = { {M[idx1][idx1], M[idx1][idx2]}, {M[idx2][idx1], M[idx2][idx2]} };
      double b_v[2] = { h * M[idx1][n_id], h * M[idx2][n_id] };
      double c_v = h * h * M[n_id][n_id] - 1.0;
      double det = M_sub[0][0]*M_sub[1][1] - M_sub[0][1]*M_sub[0][1];
      if (std::abs(det) < 1e-12) continue;
      
      double ctr[2] = { -(M_sub[1][1]*b_v[0] - M_sub[0][1]*b_v[1]) / det, -(-M_sub[1][0]*b_v[0] + M_sub[0][0]*b_v[1]) / det };
      double Q = (ctr[0]*M_sub[0][0]*ctr[0] + ctr[0]*M_sub[0][1]*ctr[1] + ctr[1]*M_sub[1][0]*ctr[0] + ctr[1]*M_sub[1][1]*ctr[1]) + 2.0 * (b_v[0]*ctr[0] + b_v[1]*ctr[1]) + c_v;
      if (Q >= 0) continue;
      
      double M_n[2][2] = { {M_sub[0][0] / (-Q), M_sub[0][1] / (-Q)}, {M_sub[1][0] / (-Q), M_sub[1][1] / (-Q)} };
      double tr = M_n[0][0] + M_n[1][1], det_n = M_n[0][0]*M_n[1][1] - M_n[0][1]*M_n[1][0];
      double disc = std::sqrt(std::max(0.0, tr*tr - 4.0*det_n));
      double l1 = (tr - disc) / 2.0, l2 = (tr + disc) / 2.0;
      
      double major = 1.0 / std::sqrt(std::max(1e-10, l1));
      double minor = 1.0 / std::sqrt(std::max(1e-10, l2));
      double vx = 1.0, vy = 0.0;
      if (std::abs(M_n[0][1]) > 1e-10) { vx = l1 - M_n[1][1]; vy = M_n[0][1]; }
      else if (std::abs(M_n[0][0] - l1) > 1e-10) { vx = M_n[0][1]; vy = l1 - M_n[0][0]; }
      
      double ang;
      if (a_idx == 1 || a_idx == 2) {
        ang = std::atan2(vx, vy);
      } else {
        ang = std::atan2(vy, vx);
      }
      double ang_wrapped = std::atan2(std::sin(2.0 * ang), std::cos(2.0 * ang)) / 2.0;
      double area = M_PI * major * minor, current_ar = major / minor;

      // Pooled bulk + GB diameters. Welford updates do not affect fA or orientation.
      if (area > diameter_min_area) {
        const double d = 2.0 * std::sqrt(area / M_PI);
        const double delta = d - dm[a_idx];
        dn[a_idx] += 1.0;
        dm[a_idx] += delta / dn[a_idx];
        m2[a_idx] += delta * (d - dm[a_idx]);
      }
      
      if (!is_on_gb) {
        count_b[a_idx]++; sum_area_b[a_idx] += area;
        sum_maj_b[a_idx] += 2.0 * major; sum_min_b[a_idx] += 2.0 * minor; sum_ar_b[a_idx] += current_ar;
        if (current_ar > 1.12) {
          count_ang_valid_b[a_idx]++;
          if (a_idx == 0)      ang_list_b_s1.push_back(ang_wrapped);
          else if (a_idx == 1) ang_list_b_s2.push_back(ang_wrapped);
          else if (a_idx == 2) ang_list_b_s3.push_back(ang_wrapped);
        }
      } else {
        count_g[a_idx]++; sum_area_g[a_idx] += area;
        sum_maj_g[a_idx] += 2.0 * major; sum_min_g[a_idx] += 2.0 * minor; sum_ar_g[a_idx] += current_ar;
        if (current_ar > 1.12) {
          count_ang_valid_g[a_idx]++;
          if (a_idx == 0)      ang_list_g_s1.push_back(ang_wrapped);
          else if (a_idx == 1) ang_list_g_s2.push_back(ang_wrapped);
          else if (a_idx == 2) ang_list_g_s3.push_back(ang_wrapped);
        }
      }
    }
  }
  
  return List::create(
    Named("count_bulk") = NumericVector::create(count_b[0], count_b[1], count_b[2]),
    Named("count_gb")   = NumericVector::create(count_g[0], count_g[1], count_g[2]),
    Named("sum_area_bulk") = NumericVector::create(sum_area_b[0], sum_area_b[1], sum_area_b[2]),
    Named("sum_area_gb")   = NumericVector::create(sum_area_g[0], sum_area_g[1], sum_area_g[2]),
    Named("diam_stats") = NumericVector::create(dn[0],dn[1],dn[2],
        dm[0],dm[1],dm[2],m2[0],m2[1],m2[2]),
    Named("sum_maj_bulk")  = NumericVector::create(sum_maj_b[0],  sum_maj_b[1],  sum_maj_b[2]),
    Named("sum_maj_gb")    = NumericVector::create(sum_maj_g[0],  sum_maj_g[1],  sum_maj_g[2]),
    Named("sum_min_bulk")  = NumericVector::create(sum_min_b[0],  sum_min_b[1],  sum_min_b[2]),
    Named("sum_min_gb")    = NumericVector::create(sum_min_g[0],  sum_min_g[1],  sum_min_g[2]),
    Named("sum_ar_bulk")   = NumericVector::create(sum_ar_b[0],   sum_ar_b[1],   sum_ar_b[2]),
    Named("sum_ar_gb")     = NumericVector::create(sum_ar_g[0],   sum_ar_g[1],   sum_ar_g[2]),
    Named("count_ang_valid_bulk") = NumericVector::create(count_ang_valid_b[0], count_ang_valid_b[1], count_ang_valid_b[2]),
    Named("count_ang_valid_gb")   = NumericVector::create(count_ang_valid_g[0], count_ang_valid_g[1], count_ang_valid_g[2]),
    Named("ang_list_s1") = wrap(ang_list_b_s1), 
    Named("ang_list_s2") = wrap(ang_list_b_s2), 
    Named("ang_list_s3") = wrap(ang_list_b_s3),
    Named("ang_list_gb_s1") = wrap(ang_list_g_s1), 
    Named("ang_list_gb_s2") = wrap(ang_list_g_s2), 
    Named("ang_list_gb_s3") = wrap(ang_list_g_s3)
  );
}
'

cppFunction(code = rcpp_mc_core_code)

rcpp_gb_label_code <- '#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerMatrix label_slice_cpp(
    NumericMatrix seeds, IntegerVector seed_ids,
    NumericVector g1, NumericVector g2,
    double coord, int n_ax, IntegerVector idx) {
  int ng1 = g1.size(), ng2 = g2.size(), n_all = seeds.nrow();
  IntegerMatrix lab(ng2, ng1);
  double p[3];
  for (int i = 0; i < ng2; ++i) {
    for (int j = 0; j < ng1; ++j) {
      p[0] = 0.0; p[1] = 0.0; p[2] = 0.0;
      p[idx[0]-1] = g1[j];
      p[idx[1]-1] = g2[i];
      p[n_ax-1]   = coord;
      double best = R_PosInf;
      int best_id = seed_ids[0];
      for (int s = 0; s < n_all; ++s) {
        double d0 = p[0]-seeds(s,0), d1 = p[1]-seeds(s,1), d2 = p[2]-seeds(s,2);
        double d  = d0*d0 + d1*d1 + d2*d2;
        if (d < best) { best = d; best_id = seed_ids[s]; }
      }
      lab(i,j) = best_id;
    }
  }
  return lab;
}
'

cppFunction(code = rcpp_gb_label_code)

# --- Topological 3D Voronoi Functions ---
calc_tetra_circumcenter <- function(p1, p2, p3, p4) {
  A <- rbind(
    c(p2 - p1, sum((p2^2 - p1^2) / 2)),
    c(p3 - p1, sum((p3^2 - p1^2) / 2)),
    c(p4 - p1, sum((p4^2 - p1^2) / 2))
  )
  M <- A[, 1:3]; b <- A[, 4]
  if (abs(det(M)) < 1e-9) return(NULL)
  return(as.vector(solve(M, b)))
}

generate_exact_voronoi_3d <- function(n_seeds, box_sz) {
  if (n_seeds <= 1) return(list()) # Single crystal bypass
  set.seed(42)
  seeds <- matrix(runif(n_seeds * 3, -box_sz/2, box_sz/2), ncol = 3)
  mirror_list <- list(seeds)
  for (dx in c(-1, 0, 1)) {
    for (dy in c(-1, 0, 1)) {
      for (dz in c(-1, 0, 1)) {
        if (dx == 0 && dy == 0 && dz == 0) next
        mirror_list[[length(mirror_list) + 1]] <- t(t(seeds) + c(dx, dy, dz) * box_sz)
      }
    }
  }
  all_seeds <- do.call(rbind, mirror_list)
  dt <- geometry::delaunayn(all_seeds)
  
  v_vertices <- matrix(NA, nrow = nrow(dt), ncol = 3)
  for (i in 1:nrow(dt)) {
    cc <- calc_tetra_circumcenter(all_seeds[dt[i,1],], all_seeds[dt[i,2],], all_seeds[dt[i,3],], all_seeds[dt[i,4],])
    if (!is.null(cc)) v_vertices[i, ] <- cc
  }
  
  facets <- list()
  pair_map <- list()
  for (i in 1:nrow(dt)) {
    if (any(is.na(v_vertices[i, ]))) next
    tet <- dt[i, ]
    pairs <- combn(tet, 2)
    for (p in 1:ncol(pairs)) {
      s1 <- pairs[1, p]; s2 <- pairs[2, p]
      if (s1 <= n_seeds || s2 <= n_seeds) {
        key <- paste(min(s1, s2), max(s1, s2), sep = "_")
        pair_map[[key]] <- c(pair_map[[key]], i)
      }
    }
  }
  
  for (key in names(pair_map)) {
    tet_indices <- pair_map[[key]]
    if (length(tet_indices) >= 3) {
      pts <- v_vertices[tet_indices, , drop = FALSE]
      pts <- pts[apply(pts, 1, function(p) all(!is.na(p) & p >= -box_sz*0.6 & p <= box_sz*0.6)), , drop = FALSE]
      
      if (nrow(pts) >= 3) {
        ctr <- colMeans(pts)
        s_ids <- as.numeric(unlist(strsplit(key, "_")))
        p1 <- all_seeds[s_ids[1], ]; p2 <- all_seeds[s_ids[2], ]
        n_vec <- (p2 - p1) / sqrt(sum((p2 - p1)^2))
        
        if (abs(n_vec[3]) < 0.9) { u <- pracma::cross(n_vec, c(0,0,1)) } else { u <- pracma::cross(n_vec, c(0,1,0)) }
        u <- u / sqrt(sum(u^2))
        v <- pracma::cross(n_vec, u); v <- v / sqrt(sum(v^2))
        
        angs <- sapply(1:nrow(pts), function(k) atan2(sum((pts[k,] - ctr) * v), sum((pts[k,] - ctr) * u)))
        pts_sorted <- pts[order(angs), ]
        
        facets[[length(facets) + 1]] <- list(
          center = ctr, normal = n_vec, vertices = pts_sorted, seed_id = s_ids[1], primary_seeds = seeds
        )
      }
    }
  }
  return(facets)
}

plot_grain_cells_rgl <- function(facets_list, n_seeds, alpha_val = 0.15) {
  if (length(facets_list) == 0 || n_seeds <= 1) return(integer(0))
  grain_colors <- rainbow(n_seeds)
  shape_ids <- integer(0)
  for (f in facets_list) {
    pts <- f$vertices
    n_pts <- nrow(pts)
    if (n_pts >= 3) {
      ctr <- colMeans(pts)
      col_idx <- if (!is.null(f$seed_id)) f$seed_id else 1
      p_color <- grain_colors[(col_idx %% n_seeds) + 1]
      
      for (k in 1:n_pts) {
        k_next <- if (k == n_pts) 1 else (k + 1)
        tri_pts <- rbind(ctr, pts[k, ], pts[k_next, ])
        id1 <- rgl::triangles3d(tri_pts, col = p_color, alpha = alpha_val, lit = TRUE, front = "fill", back = "fill")
        shape_ids <- c(shape_ids, id1)
      }
      edge_pts <- rbind(pts, pts[1, ])
      id2 <- rgl::lines3d(edge_pts, col = "#333333", alpha = 0.5, lwd = 1.2, lit = FALSE)
      shape_ids <- c(shape_ids, id2)
    }
  }
  return(shape_ids)
}

# --- Pixel-Based Grain ID Boundary Method for 2D GB Line Rendering ---
get_gb_lines_2d <- function(facets_list, plane = "XY", coord = 0, gb_res = 500L) {
  seeds <- NULL
  if (length(facets_list) > 0 && !is.null(facets_list[[1]]$primary_seeds)) {
    seeds <- as.matrix(facets_list[[1]]$primary_seeds)
  } else if (exists("grain_seeds_matrix", envir = .GlobalEnv) &&
             !is.null(get("grain_seeds_matrix", envir = .GlobalEnv))) {
    seeds <- as.matrix(get("grain_seeds_matrix", envir = .GlobalEnv))
  }
  if (is.null(seeds) || nrow(seeds) < 2) return(data.frame())
  
  box_sz <- 500
  if (exists("S_SIZE", envir = .GlobalEnv)) box_sz <- get("S_SIZE", envir = .GlobalEnv)
  
  if (plane %in% c("XY", "Z"))        { idx <- c(1L, 2L); n_ax <- 3L }
  else if (plane %in% c("YZ", "X"))   { idx <- c(2L, 3L); n_ax <- 1L }
  else if (plane %in% c("XZ", "Y"))   { idx <- c(1L, 3L); n_ax <- 2L }
  else return(data.frame())
  
  shifts <- as.matrix(expand.grid(dx = -1:1, dy = -1:1, dz = -1:1))
  mir_seeds <- matrix(0, 0, 3)
  mir_ids   <- integer(0)
  for (r in seq_len(nrow(shifts))) {
    sft <- unlist(shifts[r, ]) * box_sz
    mir_seeds <- rbind(mir_seeds, sweep(seeds, 2, sft, "+"))
    mir_ids   <- c(mir_ids, seq_len(nrow(seeds)))
  }
  
  g1 <- seq(-box_sz / 2, box_sz / 2, length.out = gb_res)
  g2 <- g1
  lab <- label_slice_cpp(as.matrix(mir_seeds), mir_ids, g1, g2, coord, n_ax, as.integer(idx))
  L <- lab
  
  lines_list <- list()
  for (i in 1:(gb_res - 1)) {
    for (j in 1:(gb_res - 1)) {
      if (L[i, j] != L[i, j + 1]) {
        lines_list[[length(lines_list) + 1]] <- c(g1[j], g2[i], g1[j + 1], g2[i])
      }
      if (L[i, j] != L[i + 1, j]) {
        lines_list[[length(lines_list) + 1]] <- c(g1[j], g2[i], g1[j], g2[i + 1])
      }
      if (L[i, j] != L[i + 1, j + 1]) {
        lines_list[[length(lines_list) + 1]] <- c(g1[j], g2[i], g1[j + 1], g2[i + 1])
      }
    }
  }
  if (length(lines_list) == 0) return(data.frame())
  mat <- do.call(rbind, lines_list)
  data.frame(x1 = mat[, 1], y1 = mat[, 2], x2 = mat[, 3], y2 = mat[, 4],
             panel = plane, stringsAsFactors = FALSE)
}

build_fitness_score_plot <- function(df) {
  cor_res <- cor.test(df$BestFitness, df$BestSolutionScore2D, method = "pearson")
  r_val <- as.numeric(cor_res$estimate)
  p_val <- as.numeric(cor_res$p.value)
  anno_text <- sprintf("Pearson r = %.3f\np-value = %.2e\nN = %d", r_val, p_val, nrow(df))
  
  ggplot(df, aes(x = BestFitness, y = BestSolutionScore2D)) +
    geom_point(aes(color = Trial), size = 3, alpha = 0.85) +
    scale_color_gradientn(
      colors = c("blue", "cyan", "yellow", "red"),
      name = "Trial"
    ) +
    geom_smooth(method = "lm", color = "firebrick2", fill = "firebrick1", alpha = 0.15, formula = y ~ x) +
    annotate("label", x = -Inf, y = Inf, label = anno_text,
             hjust = 0, vjust = 1.1, size = 4.5, fontface = "bold",
             color = "gray10", fill = "white", label.size = 0.5) +
    theme_bw() +
    labs(
      title = "Correlation between GA Best Fitness and Final Score2D",
      x = "GA Best Fitness Value (Objective Function)",
      y = "Final Score2D of GA-best solution (%)"
    ) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 11, face = "bold"),
      axis.text = element_text(size = 10),
      panel.grid.minor = element_blank()
    )
}

# =========================================================================
# --- V15.1: Isolated native OpenGL renderer (one fresh R process per PNG) ---
# =========================================================================
# No visualization is performed here in the main GA R process. The following
# function is serialized by callr and executed in a clean child R process.
# It deliberately uses the original rgl/OpenGL backend, not WebGL.
render_3d_child <- function(payload_file, image_index, filename) {
  options(rgl.useNULL = FALSE)
  d <- readRDS(payload_file)
  export_path <- dirname(payload_file)
  # All data below are precomputed by the GA process. No particles are sampled.
  mesh_list_full <- d$mesh_list_full
  mesh_list_gb <- d$mesh_list_gb
  mesh_list_bulk <- d$mesh_list_bulk
  col_full <- d$col_full
  col_gb_bulk <- d$col_gb_bulk
  facets_list_3d <- d$facets_list_3d
  SHOW_GB_LINES <- d$SHOW_GB_LINES
  IS_SINGLE_CRYSTAL <- d$IS_SINGLE_CRYSTAL
  MATRIX_ALPHA <- d$MATRIX_ALPHA
  calculated_n_grains <- d$calculated_n_grains
  REVERSE_PALETTE <- d$REVERSE_PALETTE
  s_h <- d$s_h
  S_SIZE <- d$S_SIZE

  steps_log <- file.path(export_path, sprintf("RGL_Image_%02d_steps.log", image_index))
  mark <- function(label) {
    line <- sprintf("[RGL Trial %d | Image %d | PID %d | %s] %s\n",
                    d$trial_idx, image_index, Sys.getpid(),
                    format(Sys.time(), "%H:%M:%S"), label)
    # Append to a file directly so diagnostics survive a forced child exit.
    cat(line, file = steps_log, append = TRUE)
    cat(line)
    flush.console()
  }
  mark("before library(rgl)")
  library(rgl)
  mark("after library(rgl)")

  # Original v15.0 functions: keep triangulation, orientation palette and axes.
  plot_grain_cells_rgl <- function(facets_list, n_seeds, alpha_val = 0.15) {
    if (length(facets_list) == 0 || n_seeds <= 1) return(integer(0))
    grain_colors <- rainbow(n_seeds)
    shape_ids <- integer(0)
    for (f in facets_list) {
      pts <- f$vertices
      n_pts <- nrow(pts)
      if (n_pts >= 3) {
        ctr <- colMeans(pts)
        col_idx <- if (!is.null(f$seed_id)) f$seed_id else 1
        p_color <- grain_colors[(col_idx %% n_seeds) + 1]
        
        for (k in 1:n_pts) {
          k_next <- if (k == n_pts) 1 else (k + 1)
          tri_pts <- rbind(ctr, pts[k, ], pts[k_next, ])
          id1 <- rgl::triangles3d(tri_pts, col = p_color, alpha = alpha_val, lit = TRUE, front = "fill", back = "fill")
          shape_ids <- c(shape_ids, id1)
        }
        edge_pts <- rbind(pts, pts[1, ])
        id2 <- rgl::lines3d(edge_pts, col = "#333333", alpha = 0.5, lwd = 1.2, lit = FALSE)
        shape_ids <- c(shape_ids, id2)
      }
    }
    return(shape_ids)
  }

  angle_to_color <- function(angle_rad, reverse_palette = REVERSE_PALETTE) {
    t_norm <- pmin(1, pmax(0, angle_rad / (pi / 2)))
    h_val <- if (reverse_palette) 0.66 * t_norm else 0.66 * (1 - t_norm)
    hsv(h = h_val, s = 0.8, v = 0.9)
  }

  draw_box_and_axes <- function(half_sz, total_sz) {
    wire3d(scale3d(cube3d(), half_sz, half_sz, half_sz), col = "gray50", alpha = 1, lwd = 1)
    offset <- total_sz * 0.1
    lines3d(c(half_sz, half_sz + offset * 2), c(-half_sz, -half_sz), c(-half_sz, -half_sz), col = "red2", lwd = 5)
    text3d(half_sz + offset * 3, -half_sz, -half_sz, "X", col = "red2", cex = 1.5, font = 2)
    lines3d(c(-half_sz, -half_sz), c(half_sz, half_sz + offset * 2), c(-half_sz, -half_sz), col = "green3", lwd = 5)
    text3d(-half_sz, half_sz + offset * 3, -half_sz, "Y(Up)", col = "green3", cex = 1.5, font = 2)
    lines3d(c(-half_sz, -half_sz), c(-half_sz, -half_sz), c(half_sz, half_sz + offset * 2), col = "dodgerblue3", lwd = 5)
    text3d(-half_sz, -half_sz, half_sz + offset * 3, "Z", col = "dodgerblue3", cex = 1.5, font = 2)
  }

  mark("before open3d (native OpenGL)")
  # Use a real OpenGL device: rgl.snapshot() needs the native window.
  # The window may be visible briefly. Do not use unsupported visible=FALSE
  # or a NULL device: those cannot guarantee the original native snapshot.
  dev <- open3d(windowRect = c(50, 50, 950, 950), useNULL = FALSE)
  closed <- FALSE
  on.exit({
    if (!closed) try(close3d(dev), silent = TRUE)
  }, add = TRUE)
  mark("after open3d")
  bg3d("white")
  par3d(skipRedraw = TRUE)
  aspect3d(1, 1, 1)

  if (image_index == 1L && SHOW_GB_LINES &&
      length(facets_list_3d) > 0 && !isTRUE(IS_SINGLE_CRYSTAL)) {
    mark("before plot_grain_cells_rgl")
    plot_grain_cells_rgl(facets_list_3d, n_seeds = calculated_n_grains,
                         alpha_val = MATRIX_ALPHA)
    mark("after plot_grain_cells_rgl")
  }

  # Same meshes and material properties as the five v15.0 images.
  mark("before shapelist3d")
  if (image_index == 1L || image_index == 2L) {
    if (length(mesh_list_full) > 0) {
      shapelist3d(mesh_list_full, col = col_full, alpha = 0.85, lit = TRUE)
    }
  } else if (image_index == 3L) {
    if (length(mesh_list_full) > 0) {
      shapelist3d(mesh_list_full, col = col_gb_bulk, alpha = 0.85, lit = TRUE)
    }
  } else if (image_index == 4L) {
    if (length(mesh_list_gb) > 0) {
      shapelist3d(mesh_list_gb, col = "gold", alpha = 0.85, lit = TRUE)
    }
  } else if (image_index == 5L) {
    if (length(mesh_list_bulk) > 0) {
      shapelist3d(mesh_list_bulk, col = "#FF3333", alpha = 0.85, lit = TRUE)
    }
  } else {
    stop("Unknown 3D image index: ", image_index)
  }
  mark("after shapelist3d")
  mark("before draw_box_and_axes")
  draw_box_and_axes(s_h, S_SIZE)
  mark("after draw_box_and_axes")

  # Original v15.0 orientation colorbar, unchanged.
  if (image_index == 2L) {
    Sys.sleep(0.3)
    mark("before bgplot3d")
    bgplot3d({
      cat("[bgplot3d debug] enter\n"); flush.console()
      par(mar = c(0, 0, 0, 0))
      cat("[bgplot3d debug] after par\n"); flush.console()
      plot.new()
      cat("[bgplot3d debug] after plot.new\n"); flush.console()
      test_rad <- seq(0, pi / 2, length.out = 100)
      cols <- sapply(test_rad, angle_to_color, reverse_palette = REVERSE_PALETTE)
      xl <- 0.90; yb <- 0.25; xr <- 0.93; yt <- 0.75; yy <- seq(yb, yt, length.out = 100)
      rect(xl, yy[-100], xr, yy[-1], col = cols, border = NA)
      cat("[bgplot3d debug] after rect\n"); flush.console()
      lbl_deg <- seq(0, 90, by = 15); at_pos <- seq(yb, yt, length.out = length(lbl_deg))
      text(xr + 0.01, at_pos, labels = paste0(lbl_deg, " deg"), pos = 4, cex = 0.8)
      text(xl - 0.08, yt + 0.05, "Longest axis angle to Z-axis", pos = 4, cex = 0.95, font = 2)
      cat("[bgplot3d debug] exit\n"); flush.console()
    })
    mark("after bgplot3d")
    Sys.sleep(0.3)
  }

  # Keep original order, camera, zoom and native OpenGL redraw.
  # If this is where the driver stalls, the parent can still time out the child.
  mark("before redraw")
  par3d(skipRedraw = FALSE)
  mark("after redraw")
  mark("before view3d")
  view3d(theta = 60, phi = 20, zoom = 1.0)
  mark("after view3d")
  if (image_index != 2L) Sys.sleep(0.2)

  # Export to a temporary PNG first so a timeout during PNG writing cannot
  # leave a truncated file at the final name. Verify it can actually be read.
  final_png <- file.path(export_path, filename)
  pending_png <- file.path(export_path, paste0(".", filename, ".pending.png"))
  on.exit(unlink(pending_png), add = TRUE)
  if (file.exists(pending_png)) unlink(pending_png)
  mark("before native rgl.snapshot")
  rgl.snapshot(pending_png, top = TRUE)
  if (!file.exists(pending_png) || is.na(file.info(pending_png)$size) ||
      file.info(pending_png)$size <= 0) {
    stop("rgl.snapshot did not create a nonempty PNG")
  }
  pixels <- png::readPNG(pending_png)
  if (length(dim(pixels)) < 2L || any(dim(pixels)[1:2] <= 0)) {
    stop("Invalid PNG dimensions")
  }
  rm(pixels)
  if (!suppressWarnings(file.rename(pending_png, final_png))) {
    if (!file.copy(pending_png, final_png, overwrite = TRUE)) {
      stop("Cannot save final PNG: ", final_png)
    }
    unlink(pending_png)
  }
  mark(paste("PNG saved:", filename))
  mark("before close3d")
  close3d(dev)
  closed <- TRUE
  mark("after close3d")
  invisible(list(filename = filename, pid = Sys.getpid()))
}

# Parent-side renderer. No native window is opened by this dispatcher.
# Save a complete render checkpoint; invoke one image at a time to avoid
# cumulative resources and allow other images to finish if one image stalls.
run_isolated_rgl <- function(payload, export_path, timeout_sec, keep_rds = TRUE) {
  if (!is.numeric(timeout_sec) || length(timeout_sec) != 1L ||
      !is.finite(timeout_sec) || timeout_sec <= 0) {
    stop("RGL_RENDER_TIMEOUT_SEC must be a positive finite number")
  }

  # Rendering must not change the GA random number stream.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  export_path <- normalizePath(export_path, winslash = "/", mustWork = TRUE)
  payload_file <- file.path(export_path, "RGL_Render_Data.rds")
  saveRDS(payload, payload_file, compress = TRUE)
  filenames <- c("render_3d_all_colored.png",
                 "render_3d_precipitates_only.png",
                 "render_3d_gb_blue_bulk_red.png",
                 "render_3d_gb_only.png",
                 "render_3d_intragranular_only.png")
  status_file <- file.path(export_path, "RGL_Render_Status.csv")
  results <- list()

  for (image_idx in seq_along(filenames)) {
    filename <- filenames[[image_idx]]
    prefix <- file.path(export_path, sprintf("RGL_Image_%02d", image_idx))
    stdout_file <- paste0(prefix, "_stdout.log")
    stderr_file <- paste0(prefix, "_stderr.log")
    steps_file <- paste0(prefix, "_steps.log")
    if (file.exists(steps_file)) unlink(steps_file)
    pending_png <- file.path(export_path, paste0(".", filename, ".pending.png"))
    final_png <- file.path(export_path, filename)
    cat(sprintf("\n[RGL Trial %d] Starting isolated image %d/5: %s (timeout = %g sec)\n",
                payload$trial_idx, image_idx, filename, timeout_sec))
    flush.console()
    start_time <- Sys.time()
    error_obj <- NULL

    result <- tryCatch(
      callr::r(
        func = render_3d_child,
        args = list(payload_file = payload_file,
                    image_index = image_idx,
                    filename = filename),
        libpath = .libPaths(),
        stdout = stdout_file,
        stderr = stderr_file,
        timeout = timeout_sec
      ),
      error = function(e) {
        error_obj <<- e
        NULL
      }
    )
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    png_exists <- file.exists(final_png) && isTRUE(file.info(final_png)$size > 0)
    if (is.null(error_obj) && !is.null(result) && png_exists) {
      status <- "OK"
      detail <- ""
    } else if (!is.null(error_obj)) {
      # callr may wrap processx's timeout condition in a parent condition.
      current_error <- error_obj
      timed_out <- FALSE
      for (error_depth in seq_len(10L)) {
        if (is.null(current_error)) break
        if (inherits(current_error, "system_command_timeout_error") ||
            any(grepl("timeout", class(current_error), ignore.case = TRUE))) {
          timed_out <- TRUE
          break
        }
        current_error <- current_error$parent
      }
      status <- if (timed_out) "TIMEOUT" else "ERROR"
      detail <- conditionMessage(error_obj)
    } else {
      status <- "ERROR"
      detail <- "Child finished without a valid PNG result"
    }

    # The child is no longer running after callr returns/throws. Remove only
    # its own temporary image; leave any completed PNG intact.
    if (file.exists(pending_png)) unlink(pending_png)
    cat(sprintf("[RGL Trial %d] Image %d: %s | %.1f sec | PNG exists = %s\n",
                payload$trial_idx, image_idx, status, elapsed, png_exists))
    if (nzchar(detail)) cat("[RGL] ", detail, "\n", sep = "")
    flush.console()

    results[[image_idx]] <- data.frame(
      Trial = payload$trial_idx,
      Image = image_idx,
      PNG = filename,
      Status = status,
      ElapsedSeconds = elapsed,
      PNGExists = png_exists,
      Message = detail,
      StepsLog = basename(steps_file),
      StdoutLog = basename(stdout_file),
      StderrLog = basename(stderr_file),
      stringsAsFactors = FALSE
    )
    # Update after each PNG so a partial Trial can still be diagnosed.
    write.csv(do.call(rbind, results), status_file, row.names = FALSE)
  }

  result_table <- do.call(rbind, results)
  all_ok <- all(result_table$Status == "OK")
  if (all_ok && !isTRUE(keep_rds)) unlink(payload_file)
  if (!all_ok) {
    cat(sprintf("[RGL Trial %d] Some PNGs failed; checkpoint retained. Continuing GA.\n",
                payload$trial_idx))
  }
  invisible(result_table)
}

tryCatch(
  expr = {
    cat("\n Section 1/8 completed.\n")
    execution_time <- system.time({
      
      # =========================================================================
      # --- Section 2: Configuration & Initialization ---
      # =========================================================================
      S_SIZE <- 500
      DIAM_MIN_AREA <- 10  # pixel^2, strict lower limit for d2D and d2D_SD
      diameter_sd <- function(d) {
        d <- d[is.finite(d)]
        if (length(d) < 2L) return(NA_real_)
        stats::sd(d)
      }
      diameter_score <- function(target, sim) {
        if (!is.finite(target) || target <= 0) return(NA_real_)
        if (!is.finite(sim)) return(0)
        max(0, 100 * (1 - abs(target - sim) / (1.2 * target)))
      }
      total_trials <- 50
      GA_iteration <- 100
      
      say_r <- function(msg, voice = "Microsoft David Desktop") {
        msg_esc <- gsub("'", "", msg)
        system(paste0(
          'powershell -Command "Add-Type -AssemblyName System.Speech; ',
          '$speak = New-Object System.Speech.Synthesis.SpeechSynthesizer; ',
          '$speak.SelectVoice(\'', voice, '\'); ',
          '$speak.Speak(\'', msg_esc, '\')"'
        ), wait = TRUE)
      }
      say_r2 <- function(msg, voice = "Microsoft Zira Desktop") {
        msg_esc <- gsub("'", "", msg)
        system(paste0(
          'powershell -Command "Add-Type -AssemblyName System.Speech; ',
          '$speak = New-Object System.Speech.Synthesis.SpeechSynthesizer; ',
          '$speak.SelectVoice(\'', voice, '\'); ',
          '$speak.Speak(\'', msg_esc, '\')"'
        ), wait = TRUE)
      }
      say_r("Select target particle color.")
      chosen_color <- utils::select.list(
        choices = c("black", "white"), preselect = "black", title = "Select Target Particle Color", graphics = TRUE
      )
      TARGET_COLOR <- if (is.null(chosen_color) || chosen_color == "") "black" else chosen_color
      
      N_LIMIT <- 5000 
      while (rgl.cur() > 0) close3d()
      cat("\n Section 2/8 completed.\n")
      
      # =========================================================================
      # --- Section 3: Core Analytical Functions ---
      # =========================================================================
      save_d3d_distribution <- function(d, folder, log_mu, log_sd, target_d, trial_no) {
        stopifnot(length(d) > 0L, all(is.finite(d)), all(d > 0))
        n <- length(d)
        ref_mean <- exp(log_mu + log_sd^2 / 2)
        if (log_sd < 1e-10) {
          edges <- ref_mean * seq(0.45, 1.55, by = 0.1)
        } else {
          limits <- range(d, qlnorm(c(0.001, 0.999), log_mu, log_sd))
          bins <- max(12L, min(80L, if (n < 2L) 12L else grDevices::nclass.FD(d)))
          edges <- seq(limits[1], limits[2], length.out = bins + 1L)
        }
        h <- hist(d, breaks = edges, plot = FALSE, include.lowest = TRUE)
        pct <- 100 * h$counts / n
        theory <- if (log_sd < 1e-10) {
          100 * as.numeric(h$breaks[-1] >= ref_mean & head(edges, -1) < ref_mean)
        } else 100 * diff(plnorm(edges, log_mu, log_sd))
        tab <- data.frame(Lower_px=head(edges,-1), Upper_px=tail(edges,-1),
                          Midpoint_px=h$mids, Count=h$counts,
                          Observed_percent=pct, Expected_percent=theory)
        write.csv(tab, file.path(folder,"d3D_Distribution.csv"), row.names=FALSE)
        png(file.path(folder,"d3D_Distribution.png"), width=12, height=6.5, units="in", res=300)
        on.exit(dev.off(), add=TRUE)
        ink <- "#19334B"
        par(fig=c(0,0.715,0,1), mar=c(5,5,5,1.6), mgp=c(3,0.8,0), las=1, col.axis=ink, col.lab=ink,
            fg=ink, family="sans", xaxs="i", yaxs="i")
        plot(range(edges), c(0, max(pct,theory)*1.12), type="n", bty="l",
             xlab="Volume-equivalent diameter, d3D (px)", ylab="Particle number fraction (%)")
        abline(h=axTicks(2), col="#E1E9EF")
        rect(tab$Lower_px,0,tab$Upper_px,pct,col="#337FA7",border="white")
        if (log_sd >= 1e-10) lines(h$mids,theory,col="#CB4B22",lwd=2.3)
        points(h$mids,theory,pch=16,cex=0.65,col="#CB4B22")
        mtext(sprintf("3D particle size distribution    |    Trial %03d", trial_no),side=3,line=2,adj=0,font=2,cex=1.45,col=ink)
        # Dedicated legend panel; does not obscure histogram bins.
        par(fig=c(0.715,1,0,1), new=TRUE, mar=c(5,0,5,1))
        plot.new()
        plot.window(xlim=c(0,1), ylim=c(0,1), xaxs="i", yaxs="i")
        rect(0,0,1,1,col="#F2F6F9",border="#D6E2EA")
        rect(.065,.899,.14,.943,col="#337FA7",border=NA)
        text(.18,.921,"Reconstructed particles",adj=c(0,.5),col=ink,cex=.96)
        segments(.065,.84,.14,.84,col="#CB4B22",lwd=2.3)
        points(.1025,.84,pch=16,col="#CB4B22",cex=.8)
        text(.18,.84,"Model per bin",adj=c(0,.5),col=ink,cex=.96)
        segments(.06,c(.77,.40),.94,c(.77,.40),col="#C7D7E1")
        text(.065,.71,"GA estimates",adj=c(0,.5),font=2,col="#A53C19",cex=1.06)
        text(.065,.34,"Reconstructed (3D)",adj=c(0,.5),font=2,col="#246389",cex=1.06)
        rows <- function(y, labels, values) {
          text(.065,y,labels,adj=c(0,.5),col=ink,cex=.91)
          text(.935,y,values,adj=c(1,.5),col=ink,font=2,cex=.91)
        }
        rows(c(.64,.58,.52,.46), c("da", "db", "dc", "Common log SD"),
             c(sprintf("%.3f px",target_d),
               sprintf("%.4f",log_sd)))
        rows(c(.27,.215,.16,.105,.05), c("Mean d3D","Log SD (d3D)","SD (d3D)","CV","N"),
             c(sprintf("%.3f px",mean(d)),sprintf("%.4f",sd(log(d))),
               sprintf("%.3f px",sd(d)),sprintf("%.2f%%",100*sd(d)/mean(d)),as.character(n)))
        invisible(tab)
      }
      # End of d3D distribution helper

      generate_radii <- function(base_r, p_vec, shape_mode) {
        if (shape_mode == "iso") return(c(base_r, base_r, base_r))
        if (shape_mode == "oblate") return(c(base_r, base_r, base_r * p_vec[4]))
        if (shape_mode == "prolate") return(c(base_r, base_r, base_r * p_vec[3]))
        if (shape_mode == "triaxial") return(c(base_r, base_r * p_vec[4], base_r * p_vec[3]))
      }
      
      # Same Z-Y-Z rotation as the C++ Monte Carlo kernel, including at theta = 0.
      grain_rotation <- function(theta, psi, phi) {
        c_th <- cos(theta); s_th <- sin(theta)
        c_ph <- cos(phi);   s_ph <- sin(phi)
        c_ps <- cos(psi);   s_ps <- sin(psi)
        matrix(c(
          c_ph * c_th * c_ps - s_ph * s_ps, -c_ph * c_th * s_ps - s_ph * c_ps,  c_ph * s_th,
          s_ph * c_th * c_ps + c_ph * s_ps, -s_ph * c_th * s_ps + c_ph * c_ps,  s_ph * s_th,
          -s_th * c_ps,                        s_th * s_ps,                        c_th
        ), nrow = 3, ncol = 3, byrow = TRUE)
      }

      grain_base <- function(p, single_crystal) {
        if (isTRUE(single_crystal)) {
          return(grain_rotation(theta = p[5], psi = p[6], phi = p[7]))
        }
        max_tilt <- p[5]
        if (is.na(max_tilt) || max_tilt <= 0) {
          g_theta <- 0
        } else if (max_tilt >= pi) {
          g_theta <- acos(runif(1, -1, 1))
        } else {
          g_theta <- acos(runif(1, cos(max_tilt), 1))
        }
        g_phi <- runif(1, 0, 2 * pi)
        g_psi <- runif(1, 0, 2 * pi)
        grain_rotation(theta = g_theta, psi = g_psi, phi = g_phi)
      }
      

      # Particle CSV records the realized principal frame after perturbation.
      # For an axially symmetric particle, spin about the symmetry axis is NA.
      # At a ZYZ pole only the combined in-plane rotation is observable.
      particle_angles <- function(A, mode, on_gb) {
        if (mode == "iso") return(rep(NA_real_, 3L))
        # The legacy boundary frame is left handed. Reversing one axis gives
        # the same ellipsoid in a proper rotation frame for Euler extraction.
        if (on_gb && det(A) < 0) A[, 2] <- -A[, 2]
        s <- sqrt(A[1,3]^2 + A[2,3]^2)
        theta <- atan2(s, A[3,3])
        if (s > 1e-12) {
          psi <- atan2(A[3,2], -A[3,1])
          phi <- atan2(A[2,3],  A[1,3])
        } else {
          psi <- 0
          phi <- atan2(-A[1,2], A[2,2])
        }
        if (mode != "triaxial") psi <- NA_real_
        c(theta, psi, phi)
      }

      # Compare the two implementations before starting any GA workers.
      check_grain_rotation <- function(p) {
        empty <- numeric(3L)
        probe <- run_mc_simulation_cpp(
          total_samples = 0L, mu = 0, sig = 0, p_vec = as.numeric(p),
          shape_mode = "triaxial", active_slices = 1:3, lim = 250,
          t_ang_bulk = empty, t_ang_gb = empty, t_maj_bulk = empty, t_maj_gb = empty,
          t_min_bulk = empty, t_min_gb = empty, t_fa_bulk = empty, t_fa_gb = empty,
          t_d_bulk = empty, t_d_gb = empty, t_ar_bulk = empty, t_ar_gb = empty,
          t_ang_sd_bulk = empty, t_ang_sd_gb = empty,
          n_limit = 5000, gb_ratio = 0, n_grains = 1L
        )
        stopifnot(length(probe$base_row_major) == 9L)
        R_cpp <- matrix(probe$base_row_major, nrow = 3L, byrow = TRUE)
        R_r <- grain_base(p, TRUE)
        stopifnot(max(abs(R_cpp - R_r)) < 1e-10,
                  max(abs(crossprod(R_r) - diag(3))) < 1e-10,
                  abs(det(R_r) - 1) < 1e-10)
        invisible(TRUE)
      }

      wrap_pi_period <- function(theta) atan2(sin(2 * theta), cos(2 * theta)) / 2
      
      get_section_params <- function(M, h, axis = c(0, 0, 1)) {
        axis_id <- if (length(axis) == 3) which.max(abs(axis)) else as.integer(axis)
        if (axis_id == 1) { B <- cbind(c(0, 1, 0), c(0, 0, 1)); normal_id <- 1L }
        else if (axis_id == 2) { B <- cbind(c(1, 0, 0), c(0, 0, 1)); normal_id <- 2L }
        else { B <- cbind(c(1, 0, 0), c(0, 1, 0)); normal_id <- 3L }
        
        M_sub <- t(B) %*% M %*% B
        b_vec <- h * (t(B) %*% M[, normal_id])
        c_val <- h^2 * M[normal_id, normal_id] - 1
        
        ctr <- tryCatch(-solve(M_sub, b_vec), error = function(e) NULL)
        if (is.null(ctr)) return(NULL)
        
        Q <- as.numeric(t(ctr) %*% M_sub %*% ctr + 2 * t(b_vec) %*% ctr + c_val)
        if (Q >= 0) return(NULL) 
        
        M_n <- M_sub / (-Q)
        ev <- eigen(M_n, symmetric = TRUE)
        major_idx <- which.min(ev$values); minor_idx <- which.max(ev$values)
        
        major <- 1 / sqrt(max(1e-10, ev$values[major_idx]))
        minor <- 1 / sqrt(max(1e-10, ev$values[minor_idx]))
        
        vx <- ev$vectors[1, major_idx]
        vy <- ev$vectors[2, major_idx]
        ang_plot <- atan2(vy, vx)
        
        list(major = major, minor = minor, angle = wrap_pi_period(ang_plot), ctr = as.numeric(ctr), area = pi * major * minor)
      }
      
      mean_angle_pi <- function(angles) {
        if (length(angles) == 0) return(0)
        atan2(mean(sin(2 * angles), na.rm = TRUE), mean(cos(2 * angles), na.rm = TRUE)) / 2
      }
      
      load_and_analyze <- function(label_text, angle_offset = 0) {
        say_r(label_text)
        path <- tclvalue(tkgetOpenFile(title = label_text))
        if (path == "") return(NULL)
        
        img <- readPNG(path)
        gray <- if (length(dim(img)) == 3) 0.299 * img[,,1] + 0.587 * img[,,2] + 0.114 * img[,,3] else img
        bin <- if (exists("TARGET_COLOR") && TARGET_COLOR == "black") gray <= 0.5 else gray > 0.5
        bin <- EBImage::opening(bin, EBImage::makeBrush(3, shape = "disc"))
        labels_mat <- as.matrix(EBImage::bwlabel(bin))
        
        stats_moment <- as.matrix(EBImage::computeFeatures.moment(labels_mat))
        stats_shape <- as.matrix(EBImage::computeFeatures.shape(labels_mat))
        if (nrow(stats_moment) == 0) stop("No particles detected.")
        
        area_col <- grep("area", colnames(stats_shape), ignore.case = TRUE)[1]
        area_val <- stats_shape[, area_col]
        valid_idx <- which(area_val > DIAM_MIN_AREA)
        
        ecc_idx <- grep("eccentricity", colnames(stats_moment), ignore.case = TRUE)[1]
        ar_list <- 1 / sqrt(pmax(1 - stats_moment[valid_idx, ecc_idx]^2, 1e-10))
        ar_m <- median(ar_list, na.rm = TRUE)
        
        theta_col <- grep("theta", colnames(stats_moment), ignore.case = TRUE)[1]
        raw_thetas <- as.numeric(stats_moment[valid_idx, theta_col])
        clean_thetas <- wrap_pi_period(raw_thetas + angle_offset)
        clean_thetas <- clean_thetas[!is.na(clean_thetas) & !is.nan(clean_thetas)]
        
        angle_vis <- if (length(clean_thetas) == 0) 0 else mean_angle_pi(clean_thetas)
        diff_angles <- abs(atan2(sin(2 * (clean_thetas - angle_vis)), cos(2 * (clean_thetas - angle_vis)))) / 2
        ang_sd_deg <- if (length(clean_thetas) == 0) 0 else sd(diff_angles * 180 / pi, na.rm = TRUE)
        
        diameters <- 2 * sqrt(area_val[valid_idx] / pi)
        d_m <- mean(diameters, na.rm = TRUE)
        d_sd <- diameter_sd(diameters)
        fa <- sum(bin) / length(bin)
        
        rad_max_col <- grep("radius.max", colnames(stats_shape), ignore.case = TRUE)[1]
        rad_max <- stats_shape[valid_idx, rad_max_col]
        major_m <- mean(2 * rad_max, na.rm = TRUE)
        minor_m <- mean(2 * (area_val[valid_idx] / (pi * rad_max)), na.rm = TRUE)
        
        return(list(
          d_m = d_m, d_sd = d_sd, ar_m = ar_m, angle = angle_vis, ang_sd = ang_sd_deg,
          fa = fa, binary = bin, major_m = major_m, minor_m = minor_m
        ))
      }
      
      cat("\n Section 3/8 completed.\n")
      
      # =========================================================================
      # --- Section 4: GA optimization using Monte Carlo fitness ---
      # =========================================================================
      #say_r("Section 4: Starting Genetic Algorithm Workflow")
      target1 <- load_and_analyze("Target 1: XY Plane (Z-cut)", angle_offset = 0)
      target2 <- load_and_analyze("Target 2: YZ Plane (X-cut)", angle_offset = 0)
      target3 <- load_and_analyze("Target 3: ZX Plane (Y-cut)", angle_offset = 0)
      
      targets_list <- list(target1, target2, target3)
      active_slices <- which(!sapply(targets_list, function(x) is.null(x) || length(x) == 0))
      if (length(active_slices) == 0) stop("No target image was selected. Process aborted.")
      
      say_r("Select particle symmetry.")
      tt <- tktoplevel(); tkwm.title(tt, "Shape Mode"); tkwm.geometry(tt, "350x250")
      var_mode <- tclVar("triaxial")
      tkpack(tklabel(tt, text = "Choose particle symmetry:"), pady = 10)
      modes_list <- list("iso (a=b=c)"="iso", "oblate (a=b>c)"="oblate", "prolate (a>b=c)"="prolate", "triaxial (a!=b!=c)"="triaxial")
      invisible(sapply(names(modes_list), function(label) {
        tkpack(tkradiobutton(tt, text = label, variable = var_mode, value = modes_list[[label]]), anchor = "w", padx = 30)
      }))
      tkpack(tkbutton(tt, text = " OK ", command = function() tkdestroy(tt)), pady = 15)
      tkwait.window(tt)
      shape_mode <- tclvalue(var_mode)
      rm(tt, var_mode)
      
      check_grain_rotation(c(5, 0.1, 3, 0.4, 0.73, 0.28, 1.19, 0.05))
      check_grain_rotation(c(5, 0.1, 3, 0.4, 0,    0.31, 0.72, 0.05))
      cat("[Orientation] C++ and R base rotations agree.\n")

      say_r("Select destination folder.")
      base_export_path <- tclvalue(tkchooseDirectory(title = "Select Save Directory"))
      if (base_export_path == "") base_export_path <- getwd()
      unlink(list.files(base_export_path, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
      writeLines(software, file.path(base_export_path, paste0(software, ".txt")))
      
      # The GA sees only active coordinates. Workers and Section 5 both
      # expand them into the same length-8 vector using full_l as defaults.
      full_l <- c(0.5,  0.00,  1, 0.01, 0,  0,  0,  0.01)
      full_u <- c(15.0, 0.50, 10, 1,   pi, pi, pi, 1.20)
      shape_idx <- switch(shape_mode,
        triaxial = c(3L, 4L), prolate = 3L, oblate = 4L, iso = integer(0),
        stop("Unknown particle symmetry.")
      )
      orientation_idx <- if (shape_mode == "iso") {
        integer(0)
      } else if (!isTRUE(IS_SINGLE_CRYSTAL)) {
        c(5L, 8L)
      } else if (shape_mode == "triaxial") {
        5:8
      } else {
        # Axial symmetry: choose psi = 0 as the reference for local perturbations.
        c(5L, 7L, 8L)
      }
      active_idx <- c(1L, 2L, shape_idx, orientation_idx)
      fixed_idx <- setdiff(1:8, active_idx)
      fixed_defaults <- c(0, 0, 1, 1, 0, 0, 0, 0)
      full_l[fixed_idx] <- fixed_defaults[fixed_idx]
      full_u[fixed_idx] <- fixed_defaults[fixed_idx]
      l_bounds <- full_l[active_idx]
      u_bounds <- full_u[active_idx]
      stopifnot(length(full_l) == 8L, all(l_bounds < u_bounds),
                identical(which(full_l < full_u), active_idx))
      param_names <- paste0("p", 1:8)
      param_roles <- c("mean_radius", "log_sd", "z_over_x",
                       if (shape_mode == "oblate") "z_over_x" else "y_over_x",
                       if (IS_SINGLE_CRYSTAL) "theta" else "max_tilt",
                       "psi", "phi", "perturbation_sd")
      param_roles[fixed_idx] <- "inactive"
      cat(sprintf("[GA] %s | %s | %d variables: %s\n",
                  if (IS_SINGLE_CRYSTAL) "single" else "poly", shape_mode,
                  length(active_idx), paste(param_names[active_idx], collapse = ", ")))
      all_trial_fitness <- numeric(0)
      all_trial_scores  <- numeric(0)
      
      global_best_p <- NULL; global_best_fitness <- -Inf; stagnation_counter <- 0; STAGNATION_LIMIT <- 5
      
      get_val_safe <- function(obj, field, default = 1) {
        if (!is.null(obj) && !is.null(obj[[field]]) && length(obj[[field]]) > 0 && !is.na(obj[[field]][1])) {
          return(as.numeric(obj[[field]][1]))
        }
        return(default)
      }
      
      # -----------------------------------------------------------------------
      # --- Monte Carlo objective. Section 7 independently scores the final slices. ---
      # -----------------------------------------------------------------------
      calc_fitness_pure_mc <- function(ga_p) {
        tryCatch({
          p_vec <- full_l
          p_vec[active_idx] <- ga_p
          
          sig <- max(full_l[2], p_vec[2])
          mu_val <- log(max(full_l[1], p_vec[1])) - (sig^2)/2
          total_samples <- 3000 
          lim <- S_SIZE / 2
          
          t_ang1_rad <- (if (!is.null(target1) && !is.null(target1$angle)) get_val_safe(target1, "angle", 0) else 0) 
          t_ang2_rad <- (if (!is.null(target2) && !is.null(target2$angle)) get_val_safe(target2, "angle", 0) else 0) 
          t_ang3_rad <- (if (exists("target3") && !is.null(target3) && !is.null(target3$angle)) get_val_safe(target3, "angle", 0) else 0) 
          t_angs_rad <- c(t_ang1_rad, t_ang2_rad, t_ang3_rad)
          
          maj_vec <- c(get_val_safe(target1, "major_m"), get_val_safe(target2, "major_m"), get_val_safe(if(exists("target3")) target3 else NULL, "major_m"))
          min_vec <- c(get_val_safe(target1, "minor_m"), get_val_safe(target2, "minor_m"), get_val_safe(if(exists("target3")) target3 else NULL, "minor_m"))
          fa_vec  <- c(get_val_safe(target1, "fa", 0.05), get_val_safe(target2, "fa", 0.05), get_val_safe(if(exists("target3")) target3 else NULL, "fa", 0.05))
          d_vec   <- c(get_val_safe(target1, "d_m"), get_val_safe(target2, "d_m"), get_val_safe(if(exists("target3")) target3 else NULL, "d_m"))
          ar_vec  <- c(get_val_safe(target1, "ar_m"), get_val_safe(target2, "ar_m"), get_val_safe(if(exists("target3")) target3 else NULL, "ar_m"))
          sd_vec  <- c(get_val_safe(target1, "ang_sd", 0), get_val_safe(target2, "ang_sd", 0), get_val_safe(if(exists("target3")) target3 else NULL, "ang_sd", 0))
          
          gb_r_val <- if (exists("GB_PRECIPITATE_RATIO")) as.numeric(GB_PRECIPITATE_RATIO) else 0.0
          
          if (isTRUE(IS_SINGLE_CRYSTAL)) {
            n_grains_val <- 1
          } else {
            n_grains_val <- max(4, round((S_SIZE^3) / ((pi / 6) * (MATRIX_GRAIN_MEAN_D^3))))
          }
          
          res <- run_mc_simulation_cpp(
            total_samples = as.integer(total_samples), mu = as.numeric(mu_val), sig = as.numeric(sig),
            p_vec = as.numeric(p_vec), shape_mode = as.character(shape_mode),
            active_slices = as.numeric(active_slices), lim = as.numeric(lim),
            t_ang_bulk = t_angs_rad, t_ang_gb = t_angs_rad,
            t_maj_bulk = maj_vec, t_maj_gb = maj_vec, t_min_bulk = min_vec, t_min_gb = min_vec,
            t_fa_bulk = fa_vec, t_fa_gb = fa_vec, t_d_bulk = d_vec, t_d_gb = d_vec,
            t_ar_bulk = ar_vec, t_ar_gb = ar_vec, t_ang_sd_bulk = sd_vec, t_ang_sd_gb = sd_vec,
            n_limit = as.numeric(N_LIMIT), gb_ratio = gb_r_val, n_grains = as.integer(n_grains_val),
            diameter_min_area = DIAM_MIN_AREA
          )
          
          count_b <- res$count_bulk
          count_g <- if (!is.null(res$count_gb)) res$count_gb else numeric(3)
          count_all <- count_b + count_g
          
          if (any(is.na(count_all[active_slices])) || any(count_all[active_slices] < 20)) return(-1e15)
          
          sum_area_all <- res$sum_area_bulk + res$sum_area_gb
          # Columns contain count, mean, and sum of squared deviations.
          diam <- matrix(res$diam_stats, nrow = 3L, ncol = 3L)
          dm_all <- ifelse(diam[, 1] > 0, diam[, 2], NA_real_)
          d_sd_all <- rep(NA_real_, 3L)
          ok <- diam[, 1] >= 2
          d_sd_all[ok] <- sqrt(pmax(0, diam[ok, 3]) / (diam[ok, 1] - 1))
          sum_maj_all  <- res$sum_maj_bulk  + res$sum_maj_gb
          sum_min_all  <- res$sum_min_bulk  + res$sum_min_gb
          
          fa_all  <- (sum_area_all / total_samples) / (S_SIZE^2)
          maj_all <- ifelse(count_all > 0, sum_maj_all / count_all, 0)
          min_all <- ifelse(count_all > 0, sum_min_all / count_all, 0)
          ar_all  <- ifelse(min_all > 0, maj_all / min_all, 1.0)
          
          sd_ang_vec <- numeric(3)
          median_ang_err_vec <- rep(0, 3) 
          
          for (s_i in 1:3) {
            b_list <- res[[paste0("ang_list_s", s_i)]]
            if (!is.null(b_list) && length(b_list) >= 5) {
              sim_median_ang <- atan2(median(sin(2 * b_list), na.rm = TRUE), 
                                      median(cos(2 * b_list), na.rm = TRUE)) / 2
              t_ang_r <- t_angs_rad[s_i]
              
              individual_errs <- abs(atan2(sin(2 * (b_list - t_ang_r)), 
                                           cos(2 * (b_list - t_ang_r)))) / 2
              err_deg <- median(individual_errs, na.rm = TRUE) * (180 / pi)
              median_ang_err_vec[s_i] <- err_deg
              
              diffs <- abs(atan2(sin(2 * (b_list - sim_median_ang)), 
                                 cos(2 * (b_list - sim_median_ang)))) / 2
              sd_ang_vec[s_i] <- median(diffs * 180 / pi, na.rm = TRUE) * 1.4826
            }
          }
          
          scores_vec <- rep(NA_real_, 24)
          
          sim_data <- list(
            fa = fa_all, dm = dm_all, ar = ar_all, 
            ang_err = median_ang_err_vec, ang_sd = sd_ang_vec,
            maj = maj_all, min = min_all
          )
          
          for (act_k in active_slices) {
            t_obj <- targets_list[[act_k]]
            base_idx <- (act_k - 1) * 8
            
            t_fa  <- get_val_safe(t_obj, "fa", NA)
            t_d   <- get_val_safe(t_obj, "d_m", NA)
            t_ar  <- get_val_safe(t_obj, "ar_m", NA)
            t_sd  <- get_val_safe(t_obj, "ang_sd", NA)
            t_maj <- get_val_safe(t_obj, "major_m", NA)
            t_min <- get_val_safe(t_obj, "minor_m", NA)
            
            if (!is.na(t_fa) && t_fa != 0) scores_vec[base_idx + 1] <- max(0, (1 - (abs(t_fa - sim_data$fa[act_k]) / (t_fa * 1.2))) * 100)
            scores_vec[base_idx + 2] <- diameter_score(t_d, dm_all[act_k])
            scores_vec[base_idx + 8] <- diameter_score(
              get_val_safe(t_obj, "d_sd", NA_real_), d_sd_all[act_k])
            if (!is.na(t_ar) && t_ar != 0) scores_vec[base_idx + 3] <- max(0, (1 - (abs(t_ar - sim_data$ar[act_k]) / (t_ar * 1.2))) * 100)
            scores_vec[base_idx + 4] <- max(0, 100 * (1 - pmin(sim_data$ang_err[act_k], 30) / 30))
            if (!is.na(t_sd)) scores_vec[base_idx + 5] <- max(0, 100 - (abs(t_sd - sim_data$ang_sd[act_k]) * 5))
            if (!is.na(t_maj) && t_maj != 0) scores_vec[base_idx + 6] <- max(0, (1 - (abs(t_maj - sim_data$maj[act_k]) / (t_maj * 1.2))) * 100)
            if (!is.na(t_min) && t_min != 0) scores_vec[base_idx + 7] <- max(0, (1 - (abs(t_min - sim_data$min[act_k]) / (t_min * 1.2))) * 100)
            
            if (!is.na(sim_data$ar[act_k]) && sim_data$ar[act_k] <= 1.5) {
              scores_vec[base_idx + 4] <- NA
              scores_vec[base_idx + 5] <- NA
            }
          }
          
          valid_scores <- scores_vec[!is.na(scores_vec)]
          if (length(valid_scores) == 0) return(-1e15)
          
          overall_score2d <- mean(valid_scores, na.rm = TRUE)
          
          if (is.na(overall_score2d) || is.nan(overall_score2d) || is.infinite(overall_score2d)) return(-1e15)
          return(as.numeric(overall_score2d))
        }, error = function(e) {
          return(-1e15)
        })
      }
      
      for (trial_idx in 1:total_trials) {
        cat(paste0("\n--- Starting Trial ", trial_idx, " ---\n"))
        if (exists("say_r2")) say_r2(paste0("Starting Trial ", trial_idx))
        else if (exists("say_r")) say_r(paste0("Starting Trial ", trial_idx))
        
        current_suggestions <- NULL
        if (!is.null(global_best_p)) {
          if (stagnation_counter >= STAGNATION_LIMIT) {
            msg_reset <- sprintf("\n[ISLAND MODEL] Stagnation limit (%d) reached. Fully resetting seeds for Trial %d.\n", 
                                 STAGNATION_LIMIT, trial_idx)
            cat(msg_reset)
            
            stagnation_counter <- 0
            current_suggestions <- NULL
            
            if (exists("say_r")) say_r("Stagnation limit reached. Island model fully resetting seeds.")
            if (requireNamespace("beepr", quietly = TRUE)) {
              beepr::beep(sound = 9) 
            } else {
              alarm()
            }
            
          } else {
            msg_pert <- sprintf("\n[ISLAND MODEL] Applying perturbation noise (Stagnation Level: %d/%d) for Trial %d.\n", 
                                stagnation_counter, STAGNATION_LIMIT, trial_idx)
            cat(msg_pert)
            
            if (requireNamespace("beepr", quietly = TRUE)) {
              beepr::beep(sound = 1) 
            } else {
              alarm()
            }
            
            seed_matrix <- matrix(rep(global_best_p, 25), nrow = 25, byrow = TRUE)
            noise_sd <- (0.02 + 0.01 * stagnation_counter) * (u_bounds - l_bounds)
            noise <- matrix(rnorm(25 * length(active_idx), mean = 0, sd = rep(noise_sd, each = 25)), 
                            nrow = 25, ncol = length(active_idx))
            
            seed_matrix <- seed_matrix + noise
            
            for (j in 1:length(active_idx)) {
              seed_matrix[, j] <- pmax(l_bounds[j], pmin(u_bounds[j], seed_matrix[, j]))
            }
            seed_matrix[1, ] <- global_best_p
            current_suggestions <- seed_matrix
          }
        }
        
        # Include the exact zero-SD boundary without overwriting inherited candidates.
        if (full_l[2] == 0) {
          mono <- if (is.null(current_suggestions)) {
            runif(length(active_idx), min = l_bounds, max = u_bounds)
          } else {
            as.numeric(current_suggestions[1L, ])
          }
          mono[match(2L, active_idx)] <- 0
          current_suggestions <- rbind(current_suggestions, unname(mono))
        }

        cl <- makeCluster(max(1, detectCores() - 1))
        registerDoParallel(cl)
        
        clusterExport(cl, c("rcpp_mc_core_code"), envir = environment())
        clusterEvalQ(cl, { 
          library(GA)
          library(EBImage)
          library(Rcpp)
          cppFunction(code = rcpp_mc_core_code) 
        })
        
        clusterExport(cl, c("calc_fitness_pure_mc", "get_val_safe", "DIAM_MIN_AREA", "diameter_score", "shape_mode", 
                            "target1", "target2", "target3", "targets_list", 
                            "active_slices", "S_SIZE", "full_l", "active_idx", 
                            "N_LIMIT", "l_bounds", "u_bounds", "GA_iteration", "MATRIX_GRAIN_MEAN_D", "IS_SINGLE_CRYSTAL"), envir = environment())
        
        if (exists("GB_PRECIPITATE_RATIO")) {
          clusterExport(cl, c("GB_PRECIPITATE_RATIO"), envir = environment())
        }
        
        export_path <- file.path(base_export_path, sprintf("Trial_%03d", trial_idx))
        if (!dir.exists(export_path)) dir.create(export_path, recursive = TRUE)
        
        GA_RESULTS <- tryCatch(
          {
            ga(
              type = "real-valued",
              fitness = calc_fitness_pure_mc,
              lower = l_bounds,
              upper = u_bounds,
              popSize = 500,
              maxiter = GA_iteration,
              run = 50,
              pcrossover = 0.85,
              pmutation = 0.25,
              elitism = 10,
              suggestions = current_suggestions,
              parallel = cl
            )
          },
          finally = {
            try(stopCluster(cl), silent = TRUE)
            foreach::registerDoSEQ()
            gc()
          }
        )
        
        trial_best_fitness <- as.numeric(GA_RESULTS@fitnessValue[1])
        all_trial_fitness[trial_idx] <- trial_best_fitness
        trial_best_p <- as.numeric(GA_RESULTS@solution[1, ])
        
        if (trial_best_fitness > global_best_fitness) {
          global_best_fitness <- trial_best_fitness
          global_best_p <- trial_best_p
          stagnation_counter <- 0
        } else {
          stagnation_counter <- stagnation_counter + 1
        }
        
        fitness_history <- as.data.frame(GA_RESULTS@summary)
        fitness_history$Generation <- 1:nrow(fitness_history)
        write.csv(fitness_history, file.path(export_path, "GA_Fitness_History.csv"),
                  row.names = FALSE)
        
        cat("\n Section 4/8 completed.\n")
        
        # =========================================================================
        # --- Section 5: Exact Voronoi 3D Grain Structure & Precipitates ---
        # =========================================================================
        say_r("Section 5: Building Topological Voronoi 3D Structure")
        
        VERTICAL_AXIS <- c(0, 0, 1)
        REVERSE_PALETTE <- TRUE
        
        angle_to_color <- function(angle_rad, reverse_palette = REVERSE_PALETTE) {
          t_norm <- pmin(1, pmax(0, angle_rad / (pi / 2)))
          h_val <- if (reverse_palette) 0.66 * t_norm else 0.66 * (1 - t_norm)
          hsv(h = h_val, s = 0.8, v = 0.9)
        }
        
        get_angle_color_vertical <- function(R_matrix, radii, vertical_axis = c(0, 0, 1)) {
          axis_idx <- which.max(radii)
          v_axis <- R_matrix[, axis_idx]
          v_axis <- v_axis / sqrt(sum(v_axis^2) + 1e-12)
          
          cos_theta <- pmin(1, pmax(-1, abs(sum(v_axis * vertical_axis))))
          angle_rad <- acos(cos_theta)
          list(col = angle_to_color(angle_rad), angle_deg = angle_rad * 180 / pi)
        }
        
        if (isTRUE(IS_SINGLE_CRYSTAL)) {
          calculated_n_grains <- 1
          facets_list_3d <- list()
          grain_seeds_matrix <- matrix(c(0, 0, 0), ncol = 3)
        } else {
          calculated_n_grains <- max(4, round((S_SIZE^3) / ((pi / 6) * (MATRIX_GRAIN_MEAN_D^3))))
          facets_list_3d <- generate_exact_voronoi_3d(n_seeds = calculated_n_grains, box_sz = S_SIZE)
          grain_seeds_matrix <- facets_list_3d[[1]]$primary_seeds
        }
        
        best_p_raw <- GA_RESULTS@solution[1, ]
        p_final <- full_l; p_final[active_idx] <- best_p_raw
        
        # Single-crystal base orientation is inherited exactly, not re-sampled.
        # The three local rotations at particle level still use p_final[8].
        if (isTRUE(IS_SINGLE_CRYSTAL)) check_grain_rotation(p_final)
        grain_orientations_3d <- lapply(seq_len(calculated_n_grains), function(g) {
          grain_base(p_final, IS_SINGLE_CRYSTAL)
        })

        # Separate fitted parameters from the realized particle orientations.
        ga_parameters <- data.frame(
          Parameter = param_names, Role = param_roles, Active = (1:8) %in% active_idx,
          Value = as.numeric(p_final), Lower = full_l, Upper = full_u,
          Degrees = ifelse((1:8) %in% orientation_idx, p_final * 180 / pi, NA_real_)
        )
        write.csv(ga_parameters, file.path(export_path, "GA_Parameters.csv"), row.names = FALSE)
        if (isTRUE(IS_SINGLE_CRYSTAL) && shape_mode != "iso") {
          cat(sprintf("[Orientation] Base theta=%.4f, psi=%.4f, phi=%.4f | perturbation SD=%.4f deg\n",
                      p_final[5]*180/pi, p_final[6]*180/pi, p_final[7]*180/pi, p_final[8]*180/pi))
        }

        sigma <- max(full_l[2], p_final[2])
        mu <- log(max(full_l[1], p_final[1])) - (sigma^2) / 2
        s_h <- S_SIZE / 2
        r_max_est <- exp(mu + 3 * sigma) * max(p_final[3:4], 1)
        s_h_exp <- (S_SIZE + 2 * r_max_est) / 2
        
        master_particles <- list()
        gb_r_val_sec5 <- if (exists("GB_PRECIPITATE_RATIO")) as.numeric(GB_PRECIPITATE_RATIO) else 0.0
        
        g_res_check <- 100
        pts_c <- seq(-S_SIZE / 2, S_SIZE / 2, length.out = g_res_check)
        grid_c <- as.matrix(expand.grid(x = pts_c, y = pts_c))
        
        t_fa_targets <- sapply(active_slices, function(k) get_val_safe(targets_list[[k]], "fa", 0.025))
        target_fa_mean <- mean(t_fa_targets)
        
        calc_current_fa_mean <- function(p_list) {
          if (length(p_list) == 0) return(0.0)
          occ1 <- logical(nrow(grid_c)); occ2 <- logical(nrow(grid_c)); occ3 <- logical(nrow(grid_c))
          for (p in p_list) {
            if (is.null(p)) next
            if (abs(p$pos[3]) <= p$rz_eff && !is.null(p$res_z) && p$res_z$area > 0) {
              ca <- cos(p$res_z$angle); sa <- sin(p$res_z$angle)
              dx <- grid_c[, 1] - (p$pos[1] + p$res_z$ctr[1]); dy <- grid_c[, 2] - (p$pos[2] + p$res_z$ctr[2])
              occ1 <- occ1 | (((dx * ca + dy * sa)^2 / p$res_z$major^2 + (-dx * sa + dy * ca)^2 / p$res_z$minor^2) <= 1)
            }
            if (abs(p$pos[1]) <= p$rx_eff && !is.null(p$res_x) && p$res_x$area > 0) {
              ca <- cos(p$res_x$angle); sa <- sin(p$res_x$angle)
              dx <- grid_c[, 1] - (p$pos[2] + p$res_x$ctr[1]); dy <- grid_c[, 2] - (p$pos[3] + p$res_x$ctr[2])
              occ2 <- occ2 | (((dx * ca + dy * sa)^2 / p$res_x$major^2 + (-dx * sa + dy * ca)^2 / p$res_x$minor^2) <= 1)
            }
            if (abs(p$pos[2]) <= p$ry_eff && !is.null(p$res_y) && p$res_y$area > 0) {
              ca <- cos(p$res_y$angle); sa <- sin(p$res_y$angle)
              dx <- grid_c[, 1] - (p$pos[1] + p$res_y$ctr[1]); dy <- grid_c[, 2] - (p$pos[3] + p$res_y$ctr[2])
              occ3 <- occ3 | (((dx * ca + dy * sa)^2 / p$res_y$major^2 + (-dx * sa + dy * ca)^2 / p$res_y$minor^2) <= 1)
            }
          }
          return(mean(c(sum(occ1), sum(occ2), sum(occ3))) / nrow(grid_c))
        }
        
        current_sim_fa <- 0.0
        max_safety_iterations <- 25000 
        particle_i <- 0
        
        cat(sprintf("\n[Dynamic Sampling] Starting 3D structure generation to reach Target Mean fA: %.4f\n", target_fa_mean))
        
        while ((current_sim_fa < target_fa_mean) && (particle_i < max_safety_iterations)) {
          particle_i <- particle_i + 1
          
          a_val <- rlnorm(1, mu, sigma)
          radii <- generate_radii(a_val, p_final, shape_mode) + 1e-6
          
          is_on_gb <- (!isTRUE(IS_SINGLE_CRYSTAL)) && (gb_r_val_sec5 > 0.0) && (runif(1) <= gb_r_val_sec5)
          
          if (is_on_gb && length(facets_list_3d) > 0) {
            target_facet <- facets_list_3d[[sample(1:length(facets_list_3d), 1)]]
            pts_f <- target_facet$vertices
            weights <- runif(nrow(pts_f)); weights <- weights / sum(weights)
            pos <- as.vector(colSums(pts_f * weights))
            
            cos_norm <- runif(1, -1.0, 1.0)
            sin_norm <- sqrt(max(0.0, 1.0 - cos_norm * cos_norm))
            phi_norm <- runif(1, 0.0, 2.0 * pi)
            
            nx <- sin_norm * cos(phi_norm); ny <- sin_norm * sin(phi_norm); nz <- cos_norm
            
            if (abs(nz) < 0.9) { ux <- -ny; uy <- nx; uz <- 0.0 } else { ux <- 0.0; uy <- -nz; uz <- ny }
            len_u <- sqrt(ux*ux + uy*uy + uz*uz); ux <- ux / len_u; uy <- uy / len_u; uz <- uz / len_u
            
            vx <- ny * uz - nz * uy; vy <- nz * ux - nx * uz; vz <- nx * uy - ny * ux
            
            phi_ip <- runif(1, 0.0, 2.0 * pi)
            c_ip <- cos(phi_ip); s_ip <- sin(phi_ip)
            
            maj_x <- c_ip * ux + s_ip * vx; maj_y <- c_ip * uy + s_ip * vy; maj_z <- c_ip * uz + s_ip * vz
            
            R_gb_local <- matrix(0, 3, 3)
            R_gb_local[1,3] <- maj_x; R_gb_local[2,3] <- maj_y; R_gb_local[3,3] <- maj_z
            R_gb_local[1,1] <- nx;    R_gb_local[2,1] <- ny;    R_gb_local[3,1] <- nz
            R_gb_local[1,2] <- ny*maj_z - nz*maj_y
            R_gb_local[2,2] <- nz*maj_x - nx*maj_z
            R_gb_local[3,2] <- nx*maj_y - ny*maj_x
            
            dists <- rowSums((t(t(grain_seeds_matrix) - pos))^2)
            assigned_g <- which.min(dists)
            R_grain <- grain_orientations_3d[[assigned_g]]
            
            R_final <- R_gb_local %*% R_grain
          } else {
            pos <- runif(3, -s_h_exp, s_h_exp)
            
            if (isTRUE(IS_SINGLE_CRYSTAL)) {
              assigned_g <- 1
            } else {
              dists <- rowSums((t(t(grain_seeds_matrix) - pos))^2)
              assigned_g <- which.min(dists)
            }
            R_grain <- grain_orientations_3d[[assigned_g]]
            
            da <- rnorm(1, 0, p_final[8]); db <- rnorm(1, 0, p_final[8]); dc <- rnorm(1, 0, p_final[8])
            R_pert <- matrix(c(cos(dc), -sin(dc), 0, sin(dc), cos(dc), 0, 0, 0, 1), 3, 3, byrow=TRUE) %*%
              matrix(c(cos(db), 0, sin(db), 0, 1, 0, -sin(db), 0, cos(db)), 3, 3, byrow=TRUE) %*%
              matrix(c(1, 0, 0, 0, cos(da), -sin(da), 0, sin(da), cos(da)), 3, 3, byrow=TRUE)
            
            R_final <- R_grain %*% R_pert
          }
          
          M_mat <- R_final %*% diag(1 / (radii^2)) %*% t(R_final)
          abs_R <- abs(R_final)
          color_info <- get_angle_color_vertical(R_final, radii, VERTICAL_AXIS)
          
          candidate_p <- list(
            pos = pos, radii = radii, R = R_final, M = M_mat, grain_id = assigned_g,
            ori = particle_angles(R_final, shape_mode, is_on_gb),
            rx_eff = sum(abs_R[1, ] * radii), ry_eff = sum(abs_R[2, ] * radii), rz_eff = sum(abs_R[3, ] * radii),
            res_x = get_section_params(M_mat, h = -pos[1], axis = c(1, 0, 0)),
            res_y = get_section_params(M_mat, h = -pos[2], axis = c(0, 1, 0)),
            res_z = get_section_params(M_mat, h = -pos[3], axis = c(0, 0, 1)),
            disp_col = color_info$col, is_on_gb = is_on_gb, angle_deg = color_info$angle_deg
          )
          
          master_particles[[length(master_particles) + 1]] <- candidate_p
          
          if (length(master_particles) %% 25 == 0) {
            current_sim_fa <- calc_current_fa_mean(master_particles)
          }
        }
        
        current_sim_fa <- calc_current_fa_mean(master_particles)
        if (particle_i >= max_safety_iterations) {
          cat(sprintf(
            paste0("\n*** [警告] Trial %d：生成粒子数が設定上限に達しました ***\n",
                   "生成数：%d 個 ／ 上限：%d 個\n",
                   "目標面積率：%.4f%% ／ 実際の面積率：%.4f%%（%s）\n",
                   "現在の粒子群で計算を続行します。\n"),
            trial_idx, length(master_particles), max_safety_iterations,
            100 * target_fa_mean, 100 * current_sim_fa,
            if (current_sim_fa >= target_fa_mean) "目標到達" else "目標未達"
          ))
          flush.console()
          tryCatch(beepr::beep(sound = 4),
                   warning = function(w) cat("\a"),
                   error = function(e) cat("\a"))
        }
        cat(sprintf("\n[Dynamic Sampling Complete] Total Particles: %d | Achieved fA: %.4f (Target fA: %.4f)\n\n", 
                    length(master_particles), current_sim_fa, target_fa_mean))
        
        # --- 3D mesh construction (original v15.0, no native drawing) ---
        base_mesh_fast <- subdivision3d(cube3d(), depth = 2)
        mesh_list_full <- list()
        col_full <- character()
        col_gb_bulk <- character()
        mesh_list_gb <- list()
        mesh_list_bulk <- list()
        
        for (i in seq_along(master_particles)) {
          p <- master_particles[[i]]; if (is.null(p)) next
          if (abs(p$pos[1]) > s_h || abs(p$pos[2]) > s_h || abs(p$pos[3]) > s_h) next
          
          m_tmp <- scale3d(base_mesh_fast, p$radii[1], p$radii[2], p$radii[3])
          m_tmp <- rotate3d(m_tmp, matrix = p$R)
          m_tmp <- translate3d(m_tmp, p$pos[1], p$pos[2], p$pos[3])
          
          mesh_list_full[[length(mesh_list_full) + 1]] <- m_tmp
          col_full[length(col_full) + 1] <- p$disp_col
          
          if (isTRUE(p$is_on_gb)) {
            col_gb_bulk[length(col_gb_bulk) + 1] <- "gold"
            mesh_list_gb[[length(mesh_list_gb) + 1]] <- m_tmp
          } else {
            col_gb_bulk[length(col_gb_bulk) + 1] <- "#FF3333"
            mesh_list_bulk[[length(mesh_list_bulk) + 1]] <- m_tmp
          }
        }
        
        cat(sprintf("[3D debug] full mesh count=%d\n", length(mesh_list_full))); flush.console()
        
        # --- Save all five 3D images in isolated native OpenGL R processes ---
        # No particle regeneration, sampling, or mesh simplification occurs.
        render_payload <- list(
          trial_idx = trial_idx,
          mesh_list_full = mesh_list_full,
          col_full = col_full,
          col_gb_bulk = col_gb_bulk,
          mesh_list_gb = mesh_list_gb,
          mesh_list_bulk = mesh_list_bulk,
          facets_list_3d = facets_list_3d,
          SHOW_GB_LINES = SHOW_GB_LINES,
          IS_SINGLE_CRYSTAL = IS_SINGLE_CRYSTAL,
          MATRIX_ALPHA = MATRIX_ALPHA,
          calculated_n_grains = calculated_n_grains,
          REVERSE_PALETTE = REVERSE_PALETTE,
          s_h = s_h,
          S_SIZE = S_SIZE
        )

        # Infrastructure errors (including an RDS/log write failure) must not
        # abort the GA or the scoring and CSV exports of an otherwise valid Trial.
        tryCatch(
          run_isolated_rgl(render_payload, export_path,
                           timeout_sec = RGL_RENDER_TIMEOUT_SEC,
                           keep_rds = RGL_KEEP_RENDER_DATA),
          error = function(e) {
            cat(sprintf("[RGL Trial %d] Dispatcher ERROR: %s. Continuing GA.\n",
                        trial_idx, conditionMessage(e)))
            flush.console()
          }
        )
        rm(render_payload)

        # --- Summary Statistics & Export ---
        all_angles_deg <- as.numeric(unlist(lapply(master_particles, function(p) {
          if (is.null(p) || is.null(p$angle_deg)) return(NA_real_)
          return(as.numeric(p$angle_deg))
        })))
        
        is_gb_flags <- as.logical(unlist(lapply(master_particles, function(p) {
          if (is.null(p) || is.null(p$is_on_gb)) return(FALSE)
          return(isTRUE(p$is_on_gb))
        })))
        
        valid_indices <- which(!is.na(all_angles_deg))
        
        if (length(valid_indices) > 0) {
          valid_angles <- all_angles_deg[valid_indices]
          valid_gb     <- is_gb_flags[valid_indices]
          
          bulk_angles  <- valid_angles[!valid_gb]
          gb_angles    <- valid_angles[valid_gb]
          
          final_ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
          hist_png_path <- file.path(export_path, paste0("Angle_Distribution_Combined_", final_ts, ".png"))
          
          png(hist_png_path, width = 900, height = 600, res = 150)
          par(mar = c(4.5, 4.5, 3.5, 1.5))
          
          brk <- seq(0, 90, by = 2.5)
          
          h_all  <- hist(valid_angles, breaks = brk, plot = FALSE)
          h_bulk <- if (length(bulk_angles) > 0) hist(bulk_angles, breaks = brk, plot = FALSE) else NULL
          h_gb   <- if (length(gb_angles) > 0) hist(gb_angles, breaks = brk, plot = FALSE) else NULL
          
          plot(h_all, col = "skyblue", border = "white",
               xlim = c(0, 90), ylim = c(0, max(h_all$counts) * 1.15),
               main = paste0("Angle Distribution to Z-axis (Total N = ", length(valid_angles), ")"),
               xlab = "Angle to Z-axis (degrees)", ylab = "Frequency", cex.main = 1.2, font.main = 2)
          
          if (!is.null(h_bulk)) {
            lines(h_bulk$mids, h_bulk$counts, col = "#FF5555", lwd = 2.5, type = "l")
            points(h_bulk$mids, h_bulk$counts, col = "#FF5555", pch = 16, cex = 0.6)
          }
          
          if (!is.null(h_gb)) {
            lines(h_gb$mids, h_gb$counts, col = "#D4AF37", lwd = 2.5, type = "l")
            points(h_gb$mids, h_gb$counts, col = "#D4AF37", pch = 17, cex = 0.6)
          }
          
          legend_labels <- c(paste0("All (N=", length(valid_angles), ")"),
                             paste0("Bulk (N=", length(bulk_angles), ")"))
          legend_cols   <- c(NA, "#FF5555")
          legend_lwd    <- c(NA, 2.5)
          legend_pch    <- c(NA, 16)
          legend_fill   <- c("skyblue", NA)
          legend_border <- c("white", NA)
          
          if (!is.null(h_gb)) {
            legend_labels <- c(legend_labels, paste0("GB (N=", length(gb_angles), ")"))
            legend_cols   <- c(legend_cols, "#D4AF37")
            legend_lwd    <- c(legend_lwd, 2.5)
            legend_pch    <- c(legend_pch, 17)
            legend_fill   <- c(legend_fill, NA)
            legend_border <- c(legend_border, NA)
          }
          
          legend("topright",
                 legend = legend_labels,
                 fill = legend_fill,
                 border = legend_border,
                 col = legend_cols,
                 lwd = legend_lwd,
                 pch = legend_pch,
                 bty = "n", cex = 1.0)
          
          dev.off()
          par(mfrow = c(1, 1))
          
          vols <- as.numeric(sapply(master_particles[valid_indices], function(p) (4 / 3) * pi * p$radii[1] * p$radii[2] * p$radii[3]))
          d3d_vals <- as.numeric(sapply(master_particles[valid_indices], function(p) 2 * (p$radii[1] * p$radii[2] * p$radii[3])^(1 / 3)))
          da_vals <- as.numeric(sapply(master_particles[valid_indices], function(p) 2 * sort(p$radii, decreasing = TRUE)[1]))
          db_vals <- as.numeric(sapply(master_particles[valid_indices], function(p) 2 * sort(p$radii, decreasing = TRUE)[2]))
          dc_vals <- as.numeric(sapply(master_particles[valid_indices], function(p) 2 * sort(p$radii, decreasing = TRUE)[3]))
          aspect_ratios <- as.numeric(sapply(master_particles[valid_indices], function(p) max(p$radii) / min(p$radii)))
          
          inside_mask <- as.logical(sapply(master_particles[valid_indices], function(p) all(abs(p$pos) < s_h)))
          true_vf <- sum(vols[inside_mask]) / (S_SIZE^3)
          
          validation_summary <- data.frame(
            Mean_Vol = mean(vols, na.rm = TRUE),
            Mean_d3D = mean(d3d_vals, na.rm = TRUE),
            Mean_dA = mean(da_vals, na.rm = TRUE),
            Mean_dB = mean(db_vals, na.rm = TRUE),
            Mean_dC = mean(dc_vals, na.rm = TRUE),
            Mean_Aspect_Ratio = mean(aspect_ratios, na.rm = TRUE),
            Mean_Z_Angle_Deg_All = mean(valid_angles, na.rm = TRUE),
            Z_Angle_SD_All = sd(valid_angles, na.rm = TRUE),
            Mean_Z_Angle_Deg_Bulk = if (length(bulk_angles) > 0) mean(bulk_angles, na.rm = TRUE) else NA,
            Z_Angle_SD_Bulk = if (length(bulk_angles) > 0) sd(bulk_angles, na.rm = TRUE) else NA,
            Mean_Z_Angle_Deg_GB = if (length(gb_angles) > 0) mean(gb_angles, na.rm = TRUE) else NA,
            Z_Angle_SD_GB = if (length(gb_angles) > 0) sd(gb_angles, na.rm = TRUE) else NA,
            Count_In_S_Size = sum(inside_mask, na.rm = TRUE),
            True_Vol_Fraction = true_vf
          )
          # Match the existing Mean_d3D population, including the padding region.
          # Model uses ideal radii before the numerical 1e-6 offset.
          fit_axes <- sort(2 * generate_radii(exp(mu + sigma^2 / 2), p_final, shape_mode),
                           decreasing = TRUE)
          fit_log_mu <- mean(log(fit_axes)) - sigma^2 / 2
          validation_summary$SD_d3D <- sd(d3d_vals)
          validation_summary$Log_SD_d3D <- sd(log(d3d_vals))
          validation_summary$CV_d3D <- sd(d3d_vals) / mean(d3d_vals)
          validation_summary$N_d3D <- length(d3d_vals)
          write.csv(validation_summary, file.path(export_path, paste0("3D_Validation_Final_", final_ts, ".csv")), row.names = FALSE)
          tryCatch(
            save_d3d_distribution(d3d_vals, export_path, fit_log_mu, sigma, fit_axes, trial_idx),
            error = function(e) message(sprintf("[Trial %d] d3D export failed: %s",
                                                trial_idx, conditionMessage(e)))
          )
        }
        
        
        
        cat("\n Section 5/8 completed.\n")
        say_r("Section 5 completed.")
        
        # =========================================================================
        # --- Section 6: Direct Export & Full Archive ---
        # =========================================================================
        say_r("Section 6")
        
        final_ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
        master_particles <- master_particles[!sapply(master_particles, is.null)]
        n_particles <- length(master_particles)
        
        if (n_particles > 0) {
          extract_val <- function(p, field, index = NULL) {
            if (is.null(p[[field]])) return(NA)
            val <- p[[field]]
            if (!is.null(index)) {
              if (length(val) < index) return(NA)
              return(val[index])
            }
            return(val)
          }
          
          extract_hit_flag <- function(p, pos_idx, eff_field, res_field) {
            if (!is.null(p[[res_field]])) return(abs(p$pos[pos_idx]) <= p[[eff_field]])
            return(FALSE)
          }
          
          extract_res_val <- function(p, res_field, sub_field) {
            if (is.null(p[[res_field]])) return(NA)
            val <- p[[res_field]][[sub_field]]
            if (is.null(val)) return(NA)
            return(val)
          }
          
          rad_to_deg <- 180 / pi
          
          df_list <- list(
            id              = 1:n_particles,
            pos_X           = sapply(master_particles, extract_val, field = "pos", index = 1),
            pos_Y_vertical  = sapply(master_particles, extract_val, field = "pos", index = 2),
            pos_Z           = sapply(master_particles, extract_val, field = "pos", index = 3),
            radius_X        = sapply(master_particles, extract_val, field = "radii", index = 1),
            radius_Y        = sapply(master_particles, extract_val, field = "radii", index = 2),
            radius_Z_sym    = sapply(master_particles, extract_val, field = "radii", index = 3),
            theta_deg       = sapply(master_particles, function(p) if(!is.null(p$ori)) p$ori[1] * rad_to_deg else NA),
            psi_deg         = sapply(master_particles, function(p) if(!is.null(p$ori)) p$ori[2] * rad_to_deg else NA),
            phi_deg         = sapply(master_particles, function(p) if(!is.null(p$ori)) p$ori[3] * rad_to_deg else NA),
            is_on_gb        = sapply(master_particles, function(p) if (is.null(p$is_on_gb)) FALSE else p$is_on_gb),
            is_hit_XY_Zcut  = sapply(master_particles, extract_hit_flag, pos_idx = 3, eff_field = "rz_eff", res_field = "res_z"),
            is_hit_YZ_Xcut  = sapply(master_particles, extract_hit_flag, pos_idx = 1, eff_field = "rx_eff", res_field = "res_x"),
            is_hit_ZX_Ycut  = sapply(master_particles, extract_hit_flag, pos_idx = 2, eff_field = "ry_eff", res_field = "res_y"),
            res_z_major     = sapply(master_particles, extract_res_val, res_field = "res_z", sub_field = "major"),
            res_z_minor     = sapply(master_particles, extract_res_val, res_field = "res_z", sub_field = "minor"),
            res_z_angle_deg = sapply(master_particles, extract_res_val, res_field = "res_z", sub_field = "angle") * rad_to_deg,
            res_z_area      = sapply(master_particles, extract_res_val, res_field = "res_z", sub_field = "area"),
            res_x_major     = sapply(master_particles, extract_res_val, res_field = "res_x", sub_field = "major"),
            res_x_minor     = sapply(master_particles, extract_res_val, res_field = "res_x", sub_field = "minor"),
            res_x_angle_deg = sapply(master_particles, extract_res_val, res_field = "res_x", sub_field = "angle") * rad_to_deg,
            res_x_area      = sapply(master_particles, extract_res_val, res_field = "res_x", sub_field = "area"),
            res_y_major     = sapply(master_particles, extract_res_val, res_field = "res_y", sub_field = "major"),
            res_y_minor     = sapply(master_particles, extract_res_val, res_field = "res_y", sub_field = "minor"),
            res_y_angle_deg = sapply(master_particles, extract_res_val, res_field = "res_y", sub_field = "angle") * rad_to_deg,
            res_y_area      = sapply(master_particles, extract_res_val, res_field = "res_y", sub_field = "area"),
            display_color   = sapply(master_particles, function(p) if (is.null(p$disp_col)) NA else p$disp_col),
            grain_id        = sapply(master_particles, extract_val, field = "grain_id")
          )
          
          export_df <- as.data.frame(df_list, stringsAsFactors = FALSE)
          csv_name <- file.path(export_path, paste0("Particle_Cloud_v15.2_", final_ts, ".csv"))
          write.csv(export_df, csv_name, row.names = FALSE)
          
          if (exists("GA_RESULTS") && !is.null(GA_RESULTS)) {
            final_population <- as.data.frame(GA_RESULTS@population)
            names(final_population) <- param_names[active_idx]
            write.csv(final_population,
                      file.path(export_path, paste0("GA_Final_Pop_", final_ts, ".csv")), row.names = FALSE)
          }
        }
        
        cat("\n Section 6/8 completed.\n")
        say_r("Section 6 completed")
        
        # =========================================================================
        # --- Section 7: Final Accuracy Evaluation & Visualization ---
        # =========================================================================
        say_r("Section 7: Final Verification on Master Particles")
        graphics.off()
        while (rgl::rgl.cur() > 0) {
          try(rgl::close3d(), silent = TRUE)
        }
        
        safe_val <- function(x) if (is.null(x) || length(x) == 0 || is.na(x[1]) || is.nan(x[1])) NA_real_ else as.numeric(x[1])
        safe_mean <- function(x) { x_clean <- x[!is.na(x) & !is.nan(x)]; if (length(x_clean) == 0) NA_real_ else mean(x_clean) }
        safe_median <- function(x) { x_clean <- x[!is.na(x) & !is.nan(x)]; if (length(x_clean) == 0) NA_real_ else median(x_clean) }
        
        if (length(master_particles) == 0) {
          stop("Error: master_particles from Section 5 is empty.")
        }
        
        g_res_f <- S_SIZE
        pts_f <- seq(-S_SIZE / 2 + 0.5, S_SIZE / 2 - 0.5, length.out = g_res_f)
        grid_f <- as.matrix(expand.grid(x = pts_f, y = pts_f))
        n_grid_f <- nrow(grid_f)
        
        occ1 <- logical(n_grid_f); occ2 <- logical(n_grid_f); occ3 <- logical(n_grid_f)
        s_d1 <- numeric(0); s_d2 <- numeric(0); s_d3 <- numeric(0)
        s_r1 <- numeric(0); s_r2 <- numeric(0); s_r3 <- numeric(0)
        s_e1 <- numeric(0); s_e2 <- numeric(0); s_e3 <- numeric(0)
        s_major1 <- numeric(0); s_major2 <- numeric(0); s_major3 <- numeric(0)
        s_minor1 <- numeric(0); s_minor2 <- numeric(0); s_minor3 <- numeric(0)
        
        rad_to_deg <- 180 / pi
        has_t1 <- exists("target1") && !is.null(target1) && !is.null(target1$fa)
        has_t2 <- exists("target2") && !is.null(target2) && !is.null(target2$fa)
        has_t3 <- exists("target3") && !is.null(target3) && !is.null(target3$fa)
        
        t1_obj <- if (has_t1) target1 else NULL
        t2_obj <- if (has_t2) target2 else NULL
        t3_obj <- if (has_t3) target3 else NULL
        
        for (p in master_particles) {
          if (is.null(p)) next
          
          rx_eff <- sqrt(sum((p$R[1, ] * p$radii)^2))
          ry_eff <- sqrt(sum((p$R[2, ] * p$radii)^2))
          rz_eff <- sqrt(sum((p$R[3, ] * p$radii)^2))
          
          if (abs(p$pos[3]) <= rz_eff) {
            res1 <- get_section_params(p$M, h = -p$pos[3], axis = 3L)
            if (!is.null(res1) && res1$area > 0) {
              ca <- cos(res1$angle); sa <- sin(res1$angle)
              dx <- grid_f[, 1] - (p$pos[1] + res1$ctr[1])
              dy <- grid_f[, 2] - (p$pos[2] + res1$ctr[2])
              hit1 <- ((dx * ca + dy * sa)^2 / res1$major^2 + (-dx * sa + dy * ca)^2 / res1$minor^2) <= 1
              
              if (any(hit1)) {
                occ1 <- occ1 | hit1
                if (res1$area > DIAM_MIN_AREA) s_d1 <- c(s_d1, 2 * sqrt(res1$area / pi))
                s_r1 <- c(s_r1, res1$major / res1$minor)
                s_e1 <- c(s_e1, res1$angle)
                s_major1 <- c(s_major1, 2 * res1$major); s_minor1 <- c(s_minor1, 2 * res1$minor)
              }
            }
          }
          
          if (abs(p$pos[1]) <= rx_eff) {
            res2 <- get_section_params(p$M, h = -p$pos[1], axis = 1L)
            if (!is.null(res2) && res2$area > 0) {
              ca <- cos(res2$angle); sa <- sin(res2$angle)
              dx <- grid_f[, 1] - (p$pos[2] + res2$ctr[1])
              dy <- grid_f[, 2] - (p$pos[3] + res2$ctr[2])
              hit2 <- ((dx * ca + dy * sa)^2 / res2$major^2 + (-dx * sa + dy * ca)^2 / res2$minor^2) <= 1
              
              if (any(hit2)) {
                occ2 <- occ2 | hit2
                if (res2$area > DIAM_MIN_AREA) s_d2 <- c(s_d2, 2 * sqrt(res2$area / pi))
                s_r2 <- c(s_r2, res2$major / res2$minor)
                s_e2 <- c(s_e2, res2$angle)
                s_major2 <- c(s_major2, 2 * res2$major); s_minor2 <- c(s_minor2, 2 * res2$minor)
              }
            }
          }
          
          if (abs(p$pos[2]) <= ry_eff) {
            res3 <- get_section_params(p$M, h = -p$pos[2], axis = 2L)
            if (!is.null(res3) && res3$area > 0) {
              ca <- cos(res3$angle); sa <- sin(res3$angle)
              dx <- grid_f[, 1] - (p$pos[1] + res3$ctr[1])
              dy <- grid_f[, 2] - (p$pos[3] + res3$ctr[2])
              hit3 <- ((dx * ca + dy * sa)^2 / res3$major^2 + (-dx * sa + dy * ca)^2 / res3$minor^2) <= 1
              
              if (any(hit3)) {
                occ3 <- occ3 | hit3
                if (res3$area > DIAM_MIN_AREA) s_d3 <- c(s_d3, 2 * sqrt(res3$area / pi))
                s_r3 <- c(s_r3, res3$major / res3$minor)
                s_e3 <- c(s_e3, res3$angle)
                s_major3 <- c(s_major3, 2 * res3$major); s_minor3 <- c(s_minor3, 2 * res3$minor)
              }
            }
          }
        }
        
        fa1_sim <- sum(occ1) / n_grid_f; fa2_sim <- sum(occ2) / n_grid_f; fa3_sim <- sum(occ3) / n_grid_f
        
        # Section 7 only. Match the Target raster with Cartesian axes.
        # No change to GA inputs or to the original binary image.
        get_target_angle_display <- function(target_obj, plane) {
          if (is.null(target_obj) || !length(target_obj$binary)) return(NA_real_)
          mat <- as.matrix(target_obj$binary)
          if (plane != "YZ") mat <- pracma::flipud(mat)
          lab <- as.matrix(EBImage::bwlabel(mat))
          idx <- which(lab > 0, arr.ind = TRUE)
          if (!nrow(idx)) return(NA_real_)
          groups <- split(seq_len(nrow(idx)), lab[idx])
          angles <- vapply(groups, function(ii) {
            if (length(ii) <= DIAM_MIN_AREA) return(NA_real_)
            x <- idx[ii, 2L]
            y <- -idx[ii, 1L]
            x <- x - mean(x)
            y <- y - mean(y)
            u <- mean(x^2) - mean(y^2)
            v <- 2 * mean(x * y)
            if (sqrt(u^2 + v^2) < 1e-10) return(NA_real_)
            atan2(v, u) / 2
          }, numeric(1))
          angles <- angles[is.finite(angles)]
          if (!length(angles)) return(NA_real_)
          sx <- mean(cos(2 * angles))
          sy <- mean(sin(2 * angles))
          if (sqrt(sx^2 + sy^2) < 1e-10) return(NA_real_)
          atan2(sy, sx) / 2
        }

        calc_ang_metrics <- function(sim_angles_rad, t_ang_rad) {
          if (length(sim_angles_rad) < 5 || is.na(t_ang_rad)) return(list(err = NA_real_, sd = NA_real_))

          sim_median_rad <- atan2(median(sin(2 * sim_angles_rad), na.rm = TRUE), 
                                  median(cos(2 * sim_angles_rad), na.rm = TRUE)) / 2
          
          diff_rad <- abs(atan2(sin(2 * (sim_median_rad - t_ang_rad)), 
                                cos(2 * (sim_median_rad - t_ang_rad)))) / 2
          
          err_deg <- diff_rad * (180 / pi)
          
          diffs_rad <- abs(atan2(sin(2 * (sim_angles_rad - sim_median_rad)), 
                                 cos(2 * (sim_angles_rad - sim_median_rad)))) / 2
          
          sd_deg <- median(diffs_rad * (180 / pi), na.rm = TRUE) * 1.4826
          
          return(list(err = err_deg, sd = sd_deg))
        }
        
        t_ang1_corrected <- get_target_angle_display(t1_obj, "XY")
        t_ang2_corrected <- get_target_angle_display(t2_obj, "YZ")
        t_ang3_corrected <- get_target_angle_display(t3_obj, "XZ")

        m1 <- calc_ang_metrics(s_e1, t_ang1_corrected)
        m2 <- calc_ang_metrics(s_e2, t_ang2_corrected)
        m3 <- calc_ang_metrics(s_e3, t_ang3_corrected)

        get_sim_angle_deg <- function(x) {
          x <- x[is.finite(x)]
          if (!length(x)) return(NA_real_)
          atan2(median(sin(2 * x)), median(cos(2 * x))) * 90 / pi
        }
        cat("\n--- Orientation Verification (degree) ---\n")
        print(data.frame(
          Plane = c("XY", "YZ", "XZ"),
          Target_deg = round(c(t_ang1_corrected, t_ang2_corrected,
                               t_ang3_corrected) * 180 / pi, 3),
          Simulation_deg = round(vapply(list(s_e1, s_e2, s_e3),
                                        get_sim_angle_deg, numeric(1)), 3),
          Error_deg = round(c(m1$err, m2$err, m3$err), 3)
        ), row.names = FALSE)

        ang1 <- m1$err; ang_sd1 <- m1$sd
        ang2 <- m2$err; ang_sd2 <- m2$sd
        ang3 <- m3$err; ang_sd3 <- m3$sd
        
        comparison_df <- data.frame(
          Metric = c("fA_S1", "d2D_S1", "AR_S1", "AngErr_S1", "AngSD_S1", "Major_S1", "Minor_S1", "d2D_SD_S1",
                     "fA_S2", "d2D_S2", "AR_S2", "AngErr_S2", "AngSD_S2", "Major_S2", "Minor_S2", "d2D_SD_S2",
                     "fA_S3", "d2D_S3", "AR_S3", "AngErr_S3", "AngSD_S3", "Major_S3", "Minor_S3", "d2D_SD_S3"),
          Target = c(
            if (!is.null(t1_obj)) safe_val(t1_obj$fa) else NA_real_, if (!is.null(t1_obj)) safe_val(t1_obj$d_m) else NA_real_, if (!is.null(t1_obj)) safe_val(t1_obj$ar_m) else NA_real_, 0, if (!is.null(t1_obj)) safe_val(t1_obj$ang_sd) else NA_real_, if (!is.null(t1_obj)) safe_val(t1_obj$major_m) else NA_real_, if (!is.null(t1_obj)) safe_val(t1_obj$minor_m) else NA_real_,
            if (!is.null(t1_obj)) t1_obj$d_sd else NA_real_,
            if (!is.null(t2_obj)) safe_val(t2_obj$fa) else NA_real_, if (!is.null(t2_obj)) safe_val(t2_obj$d_m) else NA_real_, if (!is.null(t2_obj)) safe_val(t2_obj$ar_m) else NA_real_, 0, if (!is.null(t2_obj)) safe_val(t2_obj$ang_sd) else NA_real_, if (!is.null(t2_obj)) safe_val(t2_obj$major_m) else NA_real_, if (!is.null(t2_obj)) safe_val(t2_obj$minor_m) else NA_real_,
            if (!is.null(t2_obj)) t2_obj$d_sd else NA_real_,
            if (!is.null(t3_obj)) safe_val(t3_obj$fa) else NA_real_, if (!is.null(t3_obj)) safe_val(t3_obj$d_m) else NA_real_, if (!is.null(t3_obj)) safe_val(t3_obj$ar_m) else NA_real_, 0, if (!is.null(t3_obj)) safe_val(t3_obj$ang_sd) else NA_real_, if (!is.null(t3_obj)) safe_val(t3_obj$major_m) else NA_real_, if (!is.null(t3_obj)) safe_val(t3_obj$minor_m) else NA_real_,
            if (!is.null(t3_obj)) t3_obj$d_sd else NA_real_
          ),
          Simulated = c(
            safe_val(fa1_sim), safe_mean(s_d1), safe_mean(s_r1), safe_val(ang1), safe_val(ang_sd1), safe_mean(s_major1), safe_mean(s_minor1), diameter_sd(s_d1),
            safe_val(fa2_sim), safe_mean(s_d2), safe_mean(s_r2), safe_val(ang2), safe_val(ang_sd2), safe_mean(s_major2), safe_mean(s_minor2), diameter_sd(s_d2),
            safe_val(fa3_sim), safe_mean(s_d3), safe_mean(s_r3), safe_val(ang3), safe_val(ang_sd3), safe_mean(s_major3), safe_mean(s_minor3), diameter_sd(s_d3)
          ),
          Score = rep(NA_real_, 24), stringsAsFactors = FALSE
        )
        
        for (i in 1:nrow(comparison_df)) {
          t_val <- comparison_df$Target[i]; s_val <- comparison_df$Simulated[i]
          if (is.na(t_val)) next
          if (grepl("^d2D(_SD)?_S[123]$", comparison_df$Metric[i])) {
            comparison_df$Score[i] <- diameter_score(t_val, s_val)
            next
          }
          if (comparison_df$Metric[i] %in% c("AngErr_S1", "AngErr_S2", "AngErr_S3")) {
            comparison_df$Score[i] <- max(0, 100 * (1 - pmin(s_val, 30) / 30))
          } else if (comparison_df$Metric[i] %in% c("AngSD_S1", "AngSD_S2", "AngSD_S3")) {
            if (!is.na(s_val)) comparison_df$Score[i] <- max(0, 100 - (abs(t_val - s_val) * 5))
          } else {
            if (!is.na(s_val) && t_val != 0) comparison_df$Score[i] <- max(0, (1 - (abs(t_val - s_val) / (t_val + t_val * 0.2))) * 100)
          }
        }
        
        if (!is.na(safe_mean(s_r1)) && safe_mean(s_r1) <= 1.5) comparison_df$Score[comparison_df$Metric %in% c("AngErr_S1", "AngSD_S1")] <- NA
        if (!is.na(safe_mean(s_r2)) && safe_mean(s_r2) <= 1.5) comparison_df$Score[comparison_df$Metric %in% c("AngErr_S2", "AngSD_S2")] <- NA
        if (!is.na(safe_mean(s_r3)) && safe_mean(s_r3) <= 1.5) comparison_df$Score[comparison_df$Metric %in% c("AngErr_S3", "AngSD_S3")] <- NA
        
        s1_score <- mean(comparison_df$Score[1:8], na.rm = TRUE)
        s2_score <- mean(comparison_df$Score[9:16], na.rm = TRUE)
        s3_score <- mean(comparison_df$Score[17:24], na.rm = TRUE)
        overall_score <- mean(comparison_df$Score, na.rm = TRUE)
        
        summary_rows <- data.frame(
          Metric = c("Mean_Score_S1", "Mean_Score_S2", "Mean_Score_S3", "Overall_Mean_Score"),
          Target = rep(NA_real_, 4), Simulated = rep(NA_real_, 4),
          Score = c(s1_score, s2_score, s3_score, overall_score), stringsAsFactors = FALSE
        )
        
        comparison_df <- rbind(comparison_df, summary_rows)
        print(comparison_df)
        final_ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
        write.csv(comparison_df, file.path(export_path, paste0("Final_Validation_", final_ts, ".csv")), row.names = FALSE)
        
        cat(sprintf("\nSection 1 Mean Score: %.2f %%\n", s1_score))
        cat(sprintf("Section 2 Mean Score: %.2f %%\n", s2_score))
        cat(sprintf("Section 3 Mean Score: %.2f %%\n", s3_score))
        cat(sprintf("Overall Mean Score  : %.2f %%\n\n", overall_score))
        
        visualize_official_3d_sections <- function(particles, t1 = NULL, t2 = NULL, t3 = NULL, 
                                                   grain_d = NA, gb_ratio = NA, trial_info = "",
                                                   s1_sc = NA, s2_sc = NA, s3_sc = NA, overall_sc = NA,
                                                   past_best_sc = NA, past_best_trial = NA, is_top_score = FALSE) {
          col_x <- "red2"; col_y <- "green3"; col_z <- "dodgerblue3"
          arr_len <- 60; org_x <- -S_SIZE / 2 + 20; org_y <- -S_SIZE / 2 + 20
          
          arrow_df <- data.frame(
            panel = c("XY", "YZ", "XZ"), 
            h_ax  = c("X", "Y", "X"), 
            v_ax  = c("Y", "Z", "Z"),
            h_col = c(col_x, col_y, col_x), 
            v_col = c(col_y, col_z, col_z)
          )
          
          if (isTRUE(IS_SINGLE_CRYSTAL)) {
            gb_lines_xy <- data.frame()
            gb_lines_yz <- data.frame()
            gb_lines_xz <- data.frame()
          } else {
            gb_lines_xy <- get_gb_lines_2d(facets_list_3d, plane = "XY", coord = 0)
            gb_lines_yz <- get_gb_lines_2d(facets_list_3d, plane = "YZ", coord = 0)
            gb_lines_xz <- get_gb_lines_2d(facets_list_3d, plane = "XZ", coord = 0)
          }
          
          create_panel <- function(target_obj = NULL, sim_df = NULL, gb_df = NULL, title = "", p_key = "XY") {
            p <- ggplot() + 
              scale_x_continuous(limits = c(-S_SIZE / 2, S_SIZE / 2)) + 
              scale_y_continuous(limits = c(-S_SIZE / 2, S_SIZE / 2))
            
            has_binary <- !is.null(target_obj) && !is.null(target_obj$binary) && length(target_obj$binary) > 0
            
            if (has_binary) {
              mat <- as.matrix(target_obj$binary)
              cor <- if (p_key == "YZ") mat else flipud(mat)
              p <- p + annotation_raster(as.raster(cor), -S_SIZE / 2, S_SIZE / 2, -S_SIZE / 2, S_SIZE / 2, interpolate = FALSE)
            } else {
              if (!is.null(gb_df) && nrow(gb_df) > 0) {
                p <- p + geom_segment(
                  data = gb_df, 
                  aes(x = x1, y = y1, xend = x2, yend = y2), 
                  color = "black", linetype = "solid", linewidth = 0.8, alpha = 0.95
                )
              }
              
              if (!is.null(sim_df) && nrow(sim_df) > 0) {
                valid_df <- sim_df[!is.na(sim_df$x0) & !is.na(sim_df$y0) & !is.na(sim_df$a) & !is.na(sim_df$b) & !is.na(sim_df$angle) & sim_df$a > 0 & sim_df$b > 0, ]
                if (nrow(valid_df) > 0) {
                  p <- p + geom_ellipse(
                    data = valid_df, 
                    aes(x0 = x0, y0 = y0, a = a, b = b, angle = angle, fill = fill_col), 
                    alpha = 0.6, color = "black", linewidth = 0.2
                  ) + scale_fill_identity()
                } else {
                  p <- p + geom_text(aes(x = 0, y = 0, label = "No particles"), color = "gray50", size = 4, fontface = "italic")
                }
              } else {
                p <- p + geom_text(aes(x = 0, y = 0, label = "No image"), color = "gray50", size = 4, fontface = "italic")
              }
            }
            
            ad <- arrow_df[arrow_df$panel == p_key, ]
            p <- p + theme_bw() + coord_fixed() + labs(subtitle = title) +
              geom_segment(aes(x = org_x, y = org_y, xend = org_x + arr_len, yend = org_y), arrow = arrow(length = unit(0.12, "cm")), color = ad$h_col, linewidth = 1) +
              geom_segment(aes(x = org_x, y = org_y, xend = org_x, yend = org_y + arr_len), arrow = arrow(length = unit(0.12, "cm")), color = ad$v_col, linewidth = 1) +
              geom_text(aes(x = org_x + arr_len + 15, y = org_y, label = ad$h_ax), color = ad$h_col, size = 3.5, fontface = "bold") +
              geom_text(aes(x = org_x, y = org_y + arr_len + 15, label = ad$v_ax), color = ad$v_col, size = 3.5, fontface = "bold") +
              theme(plot.subtitle = element_text(size = 10, face = "bold"), axis.text = element_text(size = 7), panel.grid.minor = element_blank()) +
              labs(x = ad$h_ax, y = ad$v_ax)
            
            return(p)
          }
          
          df_list <- list()
          for (p in particles) {
            if (is.null(p)) next
            rx_eff <- sqrt(sum((p$R[1, ] * p$radii)^2)); ry_eff <- sqrt(sum((p$R[2, ] * p$radii)^2)); rz_eff <- sqrt(sum((p$R[3, ] * p$radii)^2))
            is_gb <- isTRUE(p$is_on_gb)
            
            if (abs(p$pos[3]) <= rz_eff) {
              s_xy <- get_section_params(p$M, h = -p$pos[3], axis = 3L)
              if (!is.null(s_xy) && !is.na(s_xy$area) && s_xy$area > 0) df_list[[length(df_list) + 1]] <- data.frame(x0 = p$pos[1] + s_xy$ctr[1], y0 = p$pos[2] + s_xy$ctr[2], a = s_xy$major, b = s_xy$minor, angle = s_xy$angle, panel = "XY", fill_col = if (is_gb) "#B8860B" else "blue")
            }
            if (abs(p$pos[1]) <= rx_eff) {
              s_yz <- get_section_params(p$M, h = -p$pos[1], axis = 1L)
              if (!is.null(s_yz) && !is.na(s_yz$area) && s_yz$area > 0) {
                df_list[[length(df_list) + 1]] <- data.frame(
                  x0 = p$pos[2] + s_yz$ctr[1], 
                  y0 = (p$pos[3] + s_yz$ctr[2]), 
                  a = s_yz$major, b = s_yz$minor, angle = s_yz$angle, 
                  panel = "YZ", fill_col = if (is_gb) "#B8860B" else "red"
                )
              }
            }
            if (abs(p$pos[2]) <= ry_eff) {
              s_xz <- get_section_params(p$M, h = -p$pos[2], axis = 2L)
              if (!is.null(s_xz) && !is.na(s_xz$area) && s_xz$area > 0) df_list[[length(df_list) + 1]] <- data.frame(x0 = p$pos[1] + s_xz$ctr[1], y0 = p$pos[3] + s_xz$ctr[2], a = s_xz$major, b = s_xz$minor, angle = s_xz$angle, panel = "XZ", fill_col = if (is_gb) "#B8860B" else "green")
            }
          }
          all_df <- if (length(df_list) > 0) do.call(rbind, df_list) else data.frame()
          
          p1 <- create_panel(t1, NULL, NULL, "Target 1 (XY)", "XY")
          p2 <- create_panel(t2, NULL, NULL, "Target 2 (YZ)", "YZ")
          p3 <- create_panel(t3, NULL, NULL, "Target 3 (XZ)", "XZ")
          
          p4 <- create_panel(NULL, if (nrow(all_df) > 0) all_df[all_df$panel == "XY", ] else NULL, gb_lines_xy, "Official XY", "XY")
          p5 <- create_panel(NULL, if (nrow(all_df) > 0) all_df[all_df$panel == "YZ", ] else NULL, gb_lines_yz, "Official YZ", "YZ")
          p6 <- create_panel(NULL, if (nrow(all_df) > 0) all_df[all_df$panel == "XZ", ] else NULL, gb_lines_xz, "Official XZ", "XZ")
          
          title_line1 <- paste0("Official 3D Verification ", if (isTRUE(IS_SINGLE_CRYSTAL)) "(Single Crystal Mode)" else "(Polycrystal Mode)")
          title_line2 <- sprintf("Matrix Grain Mean D: %s px | GB Ratio: %.1f%% | %s", 
                                 if (isTRUE(IS_SINGLE_CRYSTAL)) "N/A" else sprintf("%.1f", as.numeric(grain_d)), 
                                 as.numeric(gb_ratio) * 100, trial_info)
          
          past_str <- if (!is.na(past_best_sc)) {
            if (!is.na(past_best_trial)) {
              sprintf("%.1f%% (#%d)", as.numeric(past_best_sc), as.integer(past_best_trial))
            } else {
              sprintf("%.1f%%", as.numeric(past_best_sc))
            }
          } else {
            "N/A"
          }
          
          s_parts <- sprintf("Score2D -> S1: %.1f%% | S2: %.1f%% | S3: %.1f%% | Overall: %.1f%% | Past Best: %s",
                             as.numeric(s1_sc), as.numeric(s2_sc), as.numeric(s3_sc), as.numeric(overall_sc), past_str)
          
          if (isTRUE(is_top_score)) {
            title_line3 <- paste0(s_parts, " (New Best!)")
            title_color <- "firebrick2"
          } else {
            title_line3 <- s_parts
            title_color <- "black"
          }
          
          full_title_text <- paste0(title_line1, "\n", title_line2, "\n", title_line3)
          
          grid_title <- textGrob(
            full_title_text, 
            gp = gpar(fontsize = 12, fontface = "bold", col = title_color)
          )
          
          png(file.path(export_path, "Official_3D_Comparison.png"), width = 15, height = 11, units = "in", res = 300)
          grid.arrange(p1, p2, p3, p4, p5, p6, ncol = 3, top = grid_title)
          dev.off()
          
          grid.newpage()
          grid.arrange(p1, p2, p3, p4, p5, p6, ncol = 3, top = grid_title)
        }
        
        current_trial_num <- if (exists("trial_idx")) trial_idx else 1
        total_trials_val  <- if (exists("total_trials")) as.integer(total_trials) else 50
        trial_str         <- sprintf("GA Trial: #%d / %d", current_trial_num, total_trials_val)
        
        grain_d_val  <- if (exists("MATRIX_GRAIN_MEAN_D")) MATRIX_GRAIN_MEAN_D else NA
        gb_ratio_val <- if (exists("GB_PRECIPITATE_RATIO")) GB_PRECIPITATE_RATIO else 0.0
        
        is_new_best <- FALSE
        past_best_val <- NA_real_
        past_best_trial_num <- NA_integer_
        
        past_scores <- if (exists("all_trial_scores")) all_trial_scores else numeric(0)
        
        if (length(past_scores) > 0) {
          best_idx <- which.max(past_scores)
          if (length(best_idx) > 0 && !is.na(past_scores[best_idx])) {
            past_best_val <- past_scores[best_idx]
            past_best_trial_num <- best_idx
            if (overall_score > past_best_val + 1e-5) {
              is_new_best <- TRUE
            }
          }
        } else {
          is_new_best <- TRUE
          past_best_val <- overall_score
          past_best_trial_num <- current_trial_num
        }
        
        visualize_official_3d_sections(
          master_particles, target1, target2, target3,
          grain_d = grain_d_val,
          gb_ratio = gb_ratio_val,
          trial_info = trial_str,
          s1_sc = s1_score,
          s2_sc = s2_score,
          s3_sc = s3_score,
          overall_sc = overall_score,
          past_best_sc = past_best_val,
          past_best_trial = past_best_trial_num,
          is_top_score = is_new_best
        )
        
        if (!exists("all_trial_scores"))  all_trial_scores  <- numeric(0)
        if (!exists("all_trial_fitness")) all_trial_fitness <- numeric(0)
        
        if (length(all_trial_fitness) < current_trial_num || is.na(all_trial_fitness[current_trial_num])) {
          curr_fit <- if (exists("GA_RESULTS") && !is.null(GA_RESULTS@fitnessValue)) {
            as.numeric(GA_RESULTS@fitnessValue[1])
          } else {
            NA_real_
          }
          all_trial_fitness[current_trial_num] <- curr_fit
        }
        
        all_trial_scores[current_trial_num] <- overall_score
        
        n_recorded_step <- min(length(all_trial_fitness), length(all_trial_scores))
        summary_df_step <- data.frame(
          Trial = seq_len(n_recorded_step),
          BestFitness = as.numeric(all_trial_fitness[seq_len(n_recorded_step)]),
          BestSolutionScore2D = as.numeric(all_trial_scores[seq_len(n_recorded_step)])
        )
        write.csv(summary_df_step, file.path(export_path, "Fitness_vs_Score2D_Summary.csv"), row.names = FALSE)
        
        valid_df_step <- summary_df_step[complete.cases(summary_df_step$BestFitness, summary_df_step$BestSolutionScore2D), ]
        if (nrow(valid_df_step) >= 3) {
          p_cor <- build_fitness_score_plot(valid_df_step)
          png(file.path(export_path, "Fitness_vs_Score2D_Correlation.png"), width = 8, height = 6, units = "in", res = 300)
          print(p_cor)
          dev.off()
          
          grid.newpage()
          print(p_cor)
        }
        
        cat("\n Section 7 completed.\n")
        say_r("Section 7 completed.")
        
        # =========================================================================
        # --- Section 8: Animation (Optional) & Summary ---
        # =========================================================================
        animation <- "no"
        if (animation == "yes") {
          say_r("Section 8: Animation")
          if (rgl.cur() > 0) try(close3d(), silent = TRUE)
          temp_ani_dir <- file.path(export_path, "temp_ani_section8")
          if (!dir.exists(temp_ani_dir)) dir.create(temp_ani_dir, recursive = TRUE)
          open3d(windowRect = c(50, 50, 950, 950)); bg3d("white"); par3d(skipRedraw = TRUE); aspect3d(1, 1, 1)
          if (SHOW_GB_LINES && length(facets_list_3d) > 0 && !isTRUE(IS_SINGLE_CRYSTAL)) plot_grain_cells_rgl(facets_list_3d, n_seeds = calculated_n_grains, alpha_val = MATRIX_ALPHA)
          if (length(mesh_list_full) > 0) shapelist3d(mesh_list_full, col = col_full, alpha = 0.85, lit = TRUE)
          wire3d(scale3d(cube3d(), s_h, s_h, s_h), col = "black", alpha = 1, lwd = 1.5)
          par3d(skipRedraw = FALSE)
          angle_step <- 5; total_frames <- 360 / angle_step
          pb_ani <- txtProgressBar(min = 0, max = total_frames, style = 3)
          for (i in 1:total_frames) {
            current_theta <- (i - 1) * angle_step
            view3d(theta = current_theta, phi = 30, zoom = 1.0) 
            try(rgl::rgl.snapshot(file.path(temp_ani_dir, sprintf("frame_view1_%03d.png", i)), fmt = "png"), silent = TRUE)
            setTxtProgressBar(pb_ani, i)
          }
          close(pb_ani)
          if (rgl.cur() > 0) try(close3d(), silent = TRUE)
          cat("\n Section 8/8 completed.\n")
        }
      } # End Trial Loop
      
      n_trials_recorded <- min(length(all_trial_fitness), length(all_trial_scores))
      summary_df <- data.frame(
        Trial = seq_len(n_trials_recorded),
        BestFitness = as.numeric(all_trial_fitness[seq_len(n_trials_recorded)]),
        BestSolutionScore2D = as.numeric(all_trial_scores[seq_len(n_trials_recorded)])
      )
      write.csv(summary_df, file.path(base_export_path, "Fitness_vs_Score2D_Summary.csv"), row.names = FALSE)
      
      valid_idx <- complete.cases(summary_df$BestFitness, summary_df$BestSolutionScore2D)
      clean_df <- summary_df[valid_idx, ]
      
      if (nrow(clean_df) >= 3) {
        p_cor <- build_fitness_score_plot(clean_df)
        png(file.path(base_export_path, "Fitness_vs_Score2D_Correlation.png"), width = 8, height = 6, units = "in", res = 300)
        print(p_cor)
        dev.off()
        
        grid.newpage()
        print(p_cor)
      } else {
        message("Warning: Insufficient data to compute correlation.")
      }
      
      csv_files <- list.files(base_export_path, pattern = "^Final_Validation.*\\.csv$", recursive = TRUE, full.names = TRUE)
      score_table <- data.frame()
      
      for (file in csv_files) {
        dat <- read.csv(file, stringsAsFactors = FALSE)
        if (nrow(dat) > 0 && "Metric" %in% colnames(dat) && "Score" %in% colnames(dat)) {
          overall_row <- dat[dat$Metric == "Overall_Mean_Score", ]
          if (nrow(overall_row) > 0 && !is.na(overall_row$Score[1])) {
            score_table <- rbind(score_table, data.frame(Trial = basename(dirname(file)), MeanScore = as.numeric(overall_row$Score[1])))
          }
        }
      }
      
      if (nrow(score_table) > 0) {
        score_table$TrialNum <- as.numeric(gsub("Trial_", "", score_table$Trial))
        score_table <- score_table[order(score_table$TrialNum), ]
        score_table$Color <- "Others"
        score_table$Color[which.max(score_table$MeanScore)] <- "Best"
        score_table$BestFitness <- NA_real_
        if (exists("all_trial_fitness") && length(all_trial_fitness) > 0) {
          valid_fit_idx <- !is.na(score_table$TrialNum) &
            score_table$TrialNum >= 1 &
            score_table$TrialNum <= length(all_trial_fitness)
          score_table$BestFitness[valid_fit_idx] <- as.numeric(all_trial_fitness[score_table$TrialNum[valid_fit_idx]])
        }
        
        write.csv(score_table, file.path(base_export_path, "MeanScore_Summary.csv"), row.names = FALSE)
        
        p <- ggplot(score_table, aes(x = factor(TrialNum), y = MeanScore, fill = Color)) +
          geom_col(width = 0.8) +
          geom_text(data = subset(score_table, Color == "Best"), aes(label = sprintf("%.2f", MeanScore)), vjust = -0.5, size = 6, fontface = "bold") +
          scale_fill_manual(values = c(Best = "red", Others = "steelblue")) +
          labs(title = "Mean Score of Each Trial", x = "Trial", y = "Mean Score") +
          scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
          coord_cartesian(clip = "off") + theme_bw(base_size = 18) +
          theme(
            plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
            axis.title = element_text(size = 20),
            axis.text.x = element_text(size = 14, angle = 90, vjust = 0.5),
            axis.text.y = element_text(size = 16),
            legend.position = "none"
          )
        
        print(p)
        ggsave(filename = file.path(base_export_path, "MeanScore_BarGraph.png"), plot = p, width = 12, height = 7, units = "in", dpi = 300)
      }
      beepr::beep(3)
    })
    cat(sprintf("Execution time: %.2f seconds\n", execution_time["elapsed"]))
  },
  error = function(e) { cat("\n[Error Enclosed]:\n"); print(e) }
)
