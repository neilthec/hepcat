// Included by sm_boson_formula.cpp beside the fixed-spin constructor.
// Every external vector occurs once in a sewn amplitude. Build the
// linear combination of its physical basis dyads before sewing so that
// all spins use the same prepared expression and event integral table.
namespace {
neutral_frame charged_basis_frame(symbolic_input& d,const std::string& code,
                                 const std::array<std::string,4>& axes) {
    std::string choice;
    for (const auto& axis:axes) choice+=axis.at(0);
    auto frame=make_neutral_frame(d,code,choice,axes);
    for (unsigned j=0;j<4;++j) {
        if (axes[j]=="h") continue;
        auto& y=frame.legs[j].polarization;
        y={};
        for (const auto axis:axes[j]) {
            choice[j]=axis;
            const auto basis=make_neutral_frame(d,code,choice,axes).legs[j].polarization;
            const auto weight=scalar::get(arena->atom("LoopInputAxis"+std::to_string(j)+axis));
            for (unsigned a=0;a<4;++a) y[a]+=weight*basis[a];
        }
    }
    return frame;
}
}
