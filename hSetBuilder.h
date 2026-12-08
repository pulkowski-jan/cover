#ifndef HSETBUILDER_H_
#define HSETBUILDER_H_

#include "capd/capdlib.h"
#include "hSet.h"
#include <functional>
using namespace capd;


struct CoordinatesBoxSetBuilder {
    IMatrix homeomorphismMatrix;
    IVector center;
    IVector supportBox;
    IVector leftUnstableBoundary;
    IVector rightUnstableBoundary;
    Interval scale;
    std::function<IVector(IVector)> poincareSectionEmbedding;
    std::function<IVector(IVector)> poincareSectionEmbeddingInverse;

    CoordinatesBoxSet build() const {
        return {
            homeomorphismMatrix, center, supportBox, leftUnstableBoundary, rightUnstableBoundary,
            scale, poincareSectionEmbedding, poincareSectionEmbeddingInverse
        };
    }
};

#endif // HSETBUILDER_H_
