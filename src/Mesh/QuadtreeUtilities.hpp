// _LICENSE_HEADER_
//
// Copyright (C) 2019 - 2025.
// Terms register on the GPL-3.0 license.
//
// This file can be redistributed and/or modified under the license terms.
//
// See top level LICENSE file for more details.
//
// This file can be used citing references in CITATION.cff file.

#ifndef __QuadtreeUtilities_H
#define __QuadtreeUtilities_H

#include "GeometryUtilities.hpp"
#include "IMeshDAO.hpp"
#include <vector>

namespace Gedim
{
namespace QuadtreeUtilities
{

struct Quadtree
{
    struct Cell2D
    {
        std::array<unsigned, 4> edges;
        std::array<unsigned, 4> vertices;

        Eigen::Vector3d barycenter;
    };

    struct Cell1D
    {
        unsigned int level = 0;
        unsigned int father = std::numeric_limits<unsigned int>::max();
        bool cut = false;
        std::array<unsigned int, 2> children;
        unsigned int mid_point_id = std::numeric_limits<unsigned int>::max();
    };

    std::vector<Cell2D> cell2Ds;
    std::vector<Cell1D> cell1Ds;

    unsigned int gap = std::numeric_limits<unsigned int>::max();
};

void initialize_data(const Gedim::GeometryUtilities geometry_utilities,
                     const Gedim::MeshMatricesDAO &mesh,
                     Gedim::QuadtreeUtilities::Quadtree &data,
                     const unsigned int &gap = std::numeric_limits<unsigned int>::max());

void quadtree_refinement(const Gedim::GeometryUtilities geometry_utilities,
                         std::vector<unsigned int> &ids_to_refine,
                         Gedim::MeshMatrices &mesh_data,
                         Gedim::MeshMatricesDAO &mesh,
                         Gedim::QuadtreeUtilities::Quadtree &data);

} // namespace QuadtreeUtilities
} // namespace Gedim

#endif
