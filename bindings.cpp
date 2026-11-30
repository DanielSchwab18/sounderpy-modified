// cppimport
<%
import pybind11
cfg['include_dirs'] = ['include', pybind11.get_include()]
cfg['compiler_args'] = ['/std:c++latest']
%>

#include <cstring>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "include/Sounding.hpp"

namespace py = pybind11;

PYBIND11_MODULE(bindings, m) {
    py::class_<Sounding>(m, "Sounding")
        .def(py::init<std::string, bool, bool, int, bool>(),
             py::arg("sounding_file_name"),
             py::arg("needs_interpolation_"),
             py::arg("interpolate_cape_"),
             py::arg("resolution_"),
             py::arg("needs_multiple_parcels_"))

        .def(py::init<std::vector<double>, std::vector<double>, std::vector<double>,
            std::vector<double>, std::vector<double>, std::vector<double>, bool, bool, int, bool>(),
             py::arg("pressure_"),
             py::arg("temperature_"),
             py::arg("dewpoint_"),
             py::arg("wind_u_"),
             py::arg("wind_v_"),
             py::arg("height_"),
             py::arg("needs_interpolation_"),
             py::arg("interpolate_cape_"),
             py::arg("resolution_"),
             py::arg("needs_multiple_parcels_"))

        //parcel buoyancy traces
        .def("get_mu_parcel_buoyancy", &Sounding::get_mu_parcel_buoyancy)
        .def("get_ml_parcel_buoyancy", &Sounding::get_ml_parcel_buoyancy)
        .def("get_sb_parcel_buoyancy", &Sounding::get_sb_parcel_buoyancy)
        .def("get_mu_entrainment_parcel_buoyancy", &Sounding::get_mu_entrainment_parcel_buoyancy)
        .def("get_ml_entrainment_parcel_buoyancy", &Sounding::get_ml_entrainment_parcel_buoyancy)
        .def("get_sb_entrainment_parcel_buoyancy", &Sounding::get_sb_entrainment_parcel_buoyancy)

        //parcel temp traces
        .def("get_mu_parcel_temp", &Sounding::get_mu_parcel_temp,
            py::arg("needs_celsius") = false)
        .def("get_ml_parcel_temp", &Sounding::get_ml_parcel_temp,
            py::arg("needs_celsius") = false)
        .def("get_sb_parcel_temp", &Sounding::get_sb_parcel_temp,
            py::arg("needs_celsius") = false)
        .def("get_mu_entrainment_parcel_temp", &Sounding::get_mu_entrainment_parcel_temp,
            py::arg("needs_celsius") = false)
        .def("get_ml_entrainment_parcel_temp", &Sounding::get_ml_entrainment_parcel_temp,
            py::arg("needs_celsius") = false)
        .def("get_sb_entrainment_parcel_temp", &Sounding::get_sb_entrainment_parcel_temp,
            py::arg("needs_celsius") = false)

        .def("get_dcape_temp", &Sounding::get_dcape_temp, py::arg("needs_celsius") = false)
        .def("get_dcape_pressure", &Sounding::get_dcape_pressure)
        .def("get_dcape", &Sounding::get_dcape)
        .def("get_dcin", &Sounding::get_dcin)

        //stp
        .def("get_stp", &Sounding::compute_stp)
        .def("get_scp", &Sounding::compute_scp)
        .def("get_ehi_0_1000", &Sounding::get_ehi_0_1000)
        .def("get_ehi_0_3000", &Sounding::get_ehi_0_3000)

        //height-variant variables
        .def("get_rh", &Sounding::get_rh,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_lapse_rate", &Sounding::get_lapse_rate,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_w", &Sounding::get_w,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_srw", &Sounding::get_srw,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_srh", &Sounding::get_srh,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_shear", &Sounding::get_shear,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_streamwise_vorticity", &Sounding::get_streamwise_vorticity,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_streamwise_vorticity_percent", &Sounding::get_streamwise_vorticity_percent,
            py::arg("min_height"), py::arg("max_height"))
        .def("get_max_lapse_rate", &Sounding::get_max_lapse_rate,
            py::arg("min_height"), py::arg("max_height"), py::arg("depth"), py::arg("interval"))

        //capes
        .def("get_sbcape", &Sounding::get_sbcape)
        .def("get_mlcape", &Sounding::get_mlcape)
        .def("get_mucape", &Sounding::get_mucape)
        .def("get_sbecape", &Sounding::get_sbecape)
        .def("get_mlecape", &Sounding::get_mlecape)
        .def("get_muecape", &Sounding::get_muecape)

        //3capes
        .def("get_sb3cape", &Sounding::get_sb3cape)
        .def("get_ml3cape", &Sounding::get_ml3cape)
        .def("get_mu3cape", &Sounding::get_mu3cape)
        .def("get_sb3ecape", &Sounding::get_sb3ecape)
        .def("get_ml3ecape", &Sounding::get_ml3ecape)
        .def("get_mu3ecape", &Sounding::get_mu3ecape)

        //6capes
        .def("get_sb6cape", &Sounding::get_sb6cape)
        .def("get_ml6cape", &Sounding::get_ml6cape)
        .def("get_mu6cape", &Sounding::get_mu6cape)
        .def("get_sb6ecape", &Sounding::get_sb6ecape)
        .def("get_ml6ecape", &Sounding::get_ml6ecape)
        .def("get_mu6ecape", &Sounding::get_mu6ecape)

        //cins
        .def("get_sbcin", &Sounding::get_sbcin)
        .def("get_mlcin", &Sounding::get_mlcin)
        .def("get_mucin", &Sounding::get_mucin)
        .def("get_sbecin", &Sounding::get_sbecin)
        .def("get_mlecin", &Sounding::get_mlecin)
        .def("get_muecin", &Sounding::get_muecin)

        //buoyancy
        .def("get_sb_B_to_height", &Sounding::get_sb_B_to_height,
            py::arg("height_limit"))
        .def("get_ml_B_to_height", &Sounding::get_ml_B_to_height,
            py::arg("height_limit"))
        .def("get_mu_B_to_height", &Sounding::get_mu_B_to_height,
            py::arg("height_limit"))

        //CAPE/CIN/3CAPE vectors
        .def("get_cape_vector", &Sounding::get_cape_vector)
        .def("get_3cape_vector", &Sounding::get_3cape_vector)
        .def("get_cin_vector", &Sounding::get_cin_vector)

        //Minimum pressures
        .def("get_sb_min_parcel_pressure", &Sounding::get_sb_min_parcel_pressure)
        .def("get_ml_min_parcel_pressure", &Sounding::get_ml_min_parcel_pressure)
        .def("get_mu_min_parcel_pressure", &Sounding::get_mu_min_parcel_pressure)

        //lfc heights and pressures
        .def("get_sb_lfc", &Sounding::get_sb_lfc)
        .def("get_sb_lfc_p", &Sounding::get_sb_lfc_p)
        .def("get_sb_e_lfc", &Sounding::get_sb_e_lfc)
        .def("get_sb_e_lfc_p", &Sounding::get_sb_e_lfc_p)
        .def("get_ml_lfc", &Sounding::get_ml_lfc)
        .def("get_ml_lfc_p", &Sounding::get_ml_lfc_p)
        .def("get_ml_e_lfc", &Sounding::get_ml_e_lfc)
        .def("get_ml_e_lfc_p", &Sounding::get_ml_e_lfc_p)
        .def("get_mu_lfc", &Sounding::get_mu_lfc)
        .def("get_mu_lfc_p", &Sounding::get_mu_lfc_p)
        .def("get_mu_e_lfc", &Sounding::get_mu_e_lfc)
        .def("get_mu_e_lfc_p", &Sounding::get_mu_e_lfc_p)

        //lcl heights and pressures
        .def("get_sb_lcl", &Sounding::get_sb_lcl)
        .def("get_sb_lcl_p", &Sounding::get_sb_lcl_p)
        .def("get_sb_e_lcl", &Sounding::get_sb_e_lcl)
        .def("get_sb_e_lcl_p", &Sounding::get_sb_e_lcl_p)
        .def("get_ml_lcl", &Sounding::get_ml_lcl)
        .def("get_ml_lcl_p", &Sounding::get_ml_lcl_p)
        .def("get_ml_e_lcl", &Sounding::get_ml_e_lcl)
        .def("get_ml_e_lcl_p", &Sounding::get_ml_e_lcl_p)
        .def("get_mu_lcl", &Sounding::get_mu_lcl)
        .def("get_mu_lcl_p", &Sounding::get_mu_lcl_p)
        .def("get_mu_e_lcl", &Sounding::get_mu_e_lcl)
        .def("get_mu_e_lcl_p", &Sounding::get_mu_e_lcl_p)

        //el heights, pressures, and temps
        .def("get_sb_el", &Sounding::get_sb_el)
        .def("get_sb_el_p", &Sounding::get_sb_el_p)
        .def("get_sb_el_t", &Sounding::get_sb_el_t)
        .def("get_sb_e_el", &Sounding::get_sb_e_el)
        .def("get_sb_e_el_p", &Sounding::get_sb_e_el_p)
        .def("get_sb_e_el_t", &Sounding::get_sb_e_el_t)
        .def("get_ml_el", &Sounding::get_ml_el)
        .def("get_ml_el_p", &Sounding::get_ml_el_p)
        .def("get_ml_el_t", &Sounding::get_ml_el_t)
        .def("get_ml_e_el", &Sounding::get_ml_e_el)
        .def("get_ml_e_el_p", &Sounding::get_ml_e_el_p)
        .def("get_ml_e_el_t", &Sounding::get_ml_e_el_t)
        .def("get_mu_el", &Sounding::get_mu_el)
        .def("get_mu_el_p", &Sounding::get_mu_el_p)
        .def("get_mu_el_t", &Sounding::get_mu_el_t)
        .def("get_mu_e_el", &Sounding::get_mu_e_el)
        .def("get_mu_e_el_p", &Sounding::get_mu_e_el_p)
        .def("get_mu_e_el_t", &Sounding::get_mu_e_el_t)
        

        //Temps and stuff
        .def("get_temperature", &Sounding::get_temperature)
        .def("get_wet_bulb_temperature", &Sounding::get_wet_bulb_temperature)
        .def("get_wet_bulb_temperature_interpolated", &Sounding::get_wet_bulb_temperature_interpolated)
        .def("get_mixing_ratio", &Sounding::get_mixing_ratio,
            py::arg("grams_per_kilogram") = false)
        .def("get_specific_humidity", &Sounding::get_specific_humidity,
            py::arg("grams_per_kilogram") = false)
        .def("get_relative_humidity", &Sounding::get_relative_humidity)
        .def("get_virtual_temperature", &Sounding::get_virtual_temperature,
            py::arg("needs_celsius") = false)
        .def("get_dewpoint", &Sounding::get_dewpoint,
            py::arg("needs_celsius") = false)
        .def("get_potential_temperature", &Sounding::get_potential_temperature)
        .def("get_equivalent_potential_temperature", &Sounding::get_equivalent_potential_temperature)
        .def("get_sfc_pressure", &Sounding::get_sfc_pressure)
        .def("get_wind_u_vector", &Sounding::get_wind_u_vector)
        .def("get_wind_v_vector", &Sounding::get_wind_v_vector)
        .def("get_freezing_point_z", &Sounding::get_freezing_point_z)
        .def("get_freezing_point_p", &Sounding::get_freezing_point_p)
        .def("get_wet_bulb_freezing_point_z", &Sounding::get_wet_bulb_freezing_point_z)
        .def("get_wet_bulb_freezing_point_p", &Sounding::get_wet_bulb_freezing_point_p)
        .def("get_pwat", &Sounding::get_pwat)

        //EIL
        .def("get_base_eil_p", &Sounding::get_base_eil_p)
        .def("get_base_eil_z", &Sounding::get_base_eil_z)
        .def("get_top_eil_p", &Sounding::get_top_eil_p)
        .def("get_top_eil_z", &Sounding::get_top_eil_z)
        
        //Storm Motions
        .def("get_rm_bunkers_u", &Sounding::get_rm_bunkers_u)
        .def("get_rm_bunkers_v", &Sounding::get_rm_bunkers_v)
        .def("get_lm_bunkers_u", &Sounding::get_lm_bunkers_u)
        .def("get_lm_bunkers_v", &Sounding::get_lm_bunkers_v)
        .def("get_mean_wind_sm_u", &Sounding::get_mean_wind_sm_u)
        .def("get_mean_wind_sm_v", &Sounding::get_mean_wind_sm_v)
        .def("get_mcs", &Sounding::get_corfidi_mcs)
        .def("get_dtm_u", &Sounding::get_dtm_u)
        .def("get_dtm_v", &Sounding::get_dtm_v)

        //srw and vorticities
        .def("get_srw_vector", &Sounding::get_srw_vector)
        .def("get_horizontal_vorticity_vector", &Sounding::get_horizontal_vorticity_vector)
        .def("get_streamwise_vorticity_vector", &Sounding::get_streamwise_vorticity_vector)
        .def("get_streamwise_vorticity_percent_vector", &Sounding::get_streamwise_vorticity_percent_vector)
        

        .def("get_height", &Sounding::get_height)
        .def("get_pressure", &Sounding::get_pressure)

        .def("get_dgz", &Sounding::get_dgz)
        .def("get_hgz", &Sounding::get_hgz)
        .def("get_pbl_top", &Sounding::get_pbl_top);
}