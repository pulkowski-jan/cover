#ifndef HSETBUILDER_H_
#define HSETBUILDER_H_

#include "capd/capdlib.h"
#include <functional>
using namespace capd;

struct CoordinatesBoxSetBuilder {
    IMatrix homeomorphismMatrix;
    IMatrix homeomorphismInverseMatrix;
    IVector center;
    IVector supportBox;
    IVector unstableBoundary[2];
    Interval scale;
    std::function<IVector(IVector)> poincareSectionEmbedding;
    std::function <IVector(IVector)> poincareSectionEmbeddingInverse;
};

#endif // HSETBUILDER_H_
