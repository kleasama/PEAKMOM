            nb[t].erase(std::unique(nb[t].begin(), nb[t].end()), nb[t].end());
            touch_ids_.insert(touch_ids_.end(), nb[t].begin(), nb[t].end());
            touch_off_.push_back(static_cast<i32>(touch_ids_.size()));
        }
        touch_z_.resize(9 * touch_ids_.size());
        touch_state_.reset(new std::atomic<unsigned char>[touch_ids_.size()]());
    }
    if (unit_ == 0) {
        double d = 0;
        for (i32 t = 0; t < nt; t++) {
            const double* v = &mesh_.v[9 * static_cast<std::size_t>(t)];
            double m = 0;
            for (int i = 0; i < 3; i++) {
                const double *p = v + 3 * i, *q = v + 3 * ((i + 1) % 3);
                m = std::max(m, std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]));
            }
            d += m;
        }
        unit_ = std::exp2(std::round(std::log2(d / nt)));
    }
}

// Cache slot of a cached pair, -1 for any other pair or without the cache.
