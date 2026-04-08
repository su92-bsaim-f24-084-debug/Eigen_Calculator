from flask import Flask, render_template, request, jsonify
from sympy import symbols, Matrix, eye, solve, Rational, simplify, denom
from functools import reduce
import math

app = Flask(__name__)
lamb = symbols('λ')


@app.route('/')
def index():
    return render_template('index.html')


@app.route('/calculate', methods=['POST'])
def calculate():
    try:
        data = request.get_json()
        values = data['matrix']
        size = data.get('size', 3)

        rows = []
        for i in range(size):
            row = [Rational(values[i * size + j]) for j in range(size)]
            rows.append(row)

        A = Matrix(rows)
        I = eye(size)
        steps = {}

        steps['step1'] = {
            'title': 'Step 1: Input Matrix A',
            'content': matrix_to_html(A)
        }
        step1_expr = A - lamb * I
        steps['step2'] = {
            'title': 'Step 2: Form  A − λI',
            'content': matrix_to_html(step1_expr)
        }
        determinant = step1_expr.det()
        steps['step3'] = {
            'title': 'Step 3: Characteristic Equation  |A − λI| = 0',
            'content': f'<span class="expr">{str(determinant)} = 0</span>'
        }
        e_v = solve(determinant, lamb)
        steps['step4'] = {
            'title': 'Step 4: Eigenvalues (λ)',
            'content': ', '.join([f'<span class="lam-chip">λ = {v}</span>' for v in e_v])
        }

        if size == 3:
            sir_steps = []
            for idx, i in enumerate(e_v):
                t_m = A - i * I
                x1 = t_m[4] * t_m[8] - t_m[5] * t_m[7]
                x2 = -(t_m[3] * t_m[8] - t_m[5] * t_m[6])
                x3 = t_m[3] * t_m[7] - t_m[4] * t_m[6]
                sir_steps.append({
                    'lambda': str(i),
                    'matrix': matrix_to_html(t_m),
                    'x1': str(x1), 'x2': str(x2), 'x3': str(x3),
                    'step_num': idx + 5
                })

            correct_steps = []
            eigvecs = A.eigenvects()
            step_offset = len(e_v) + 5
            for idx, (eigenval, multiplicity, vectors) in enumerate(eigvecs):
                vecs_data = []
                for vec in vectors:
                    v0, v1, v2 = vec[0], vec[1], vec[2]
                    vecs_data.append({
                        'x1': str(v0), 'x2': str(v1), 'x3': str(v2),
                        'ratio': ratio_str([v0, v1, v2])
                    })
                correct_steps.append({
                    'lambda': str(eigenval),
                    'vectors': vecs_data,
                    'step_num': step_offset + idx
                })

            return jsonify({
                'success': True, 'size': 3,
                'steps': steps,
                'sir_steps': sir_steps,
                'correct_steps': correct_steps,
                'eigenvalues': [str(v) for v in e_v]
            })

        else:
            correct_steps = []
            eigvecs = A.eigenvects()
            for idx, (eigenval, multiplicity, vectors) in enumerate(eigvecs):
                vecs_data = []
                for vec in vectors:
                    v0, v1 = vec[0], vec[1]
                    vecs_data.append({
                        'x1': str(v0), 'x2': str(v1),
                        'ratio': ratio_str([v0, v1])
                    })
                correct_steps.append({
                    'lambda': str(eigenval),
                    'vectors': vecs_data,
                    'step_num': idx + 5
                })

            return jsonify({
                'success': True, 'size': 2,
                'steps': steps,
                'correct_steps': correct_steps,
                'eigenvalues': [str(v) for v in e_v]
            })

    except Exception as e:
        return jsonify({'success': False, 'error': str(e)})


def ratio_str(components):
    try:
        cleaned = [simplify(c) for c in components]
        pivot = next((c for c in cleaned if c != 0), None)
        if pivot is None:
            return None
        normed = [simplify(c / pivot) for c in cleaned]
        denoms = [int(denom(n)) for n in normed]
        lcm_val = reduce(lambda a, b: a * b // math.gcd(a, b), denoms, 1)
        ints = [simplify(n * lcm_val) for n in normed]
        return ' : '.join(str(x) for x in ints)
    except Exception:
        return None


def matrix_to_html(m):
    rows = m.tolist()
    html = '<table class="mtx"><tbody>'
    for row in rows:
        html += '<tr>' + ''.join(f'<td>{cell}</td>' for cell in row) + '</tr>'
    html += '</tbody></table>'
    return html


if __name__ == '__main__':
    app.run(debug=True)
